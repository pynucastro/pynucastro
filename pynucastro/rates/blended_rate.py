"""Classes and methods for blending low-temperature weak rates with
high-temperature tabulated weak rates.

"""

import copy

import matplotlib.pyplot as plt
import numpy as np
from scipy.special import logsumexp

from pynucastro.rates.rate import (Rate, cxx_rate_func_args, need_state,
                                   py_rate_func_args)
from pynucastro.rates.reaclib_rate import ReacLibRate
from pynucastro.rates.starlib_rate import StarLibRate
from pynucastro.rates.tabular_rate import TabularWeakRate
from pynucastro.rates.temperature_tabular_rate import TemperatureTabularRate

# Default transition temperatures (in K) following MESA
# (Paxton et al. 2015, ApJS 220, 15, Section 8.1).
DEFAULT_LIGHT_Z_CUTOFF = 26
DEFAULT_LIGHT_T_OFF = 1.0e7
DEFAULT_LIGHT_T_ON = 2.0e7
DEFAULT_HEAVY_T_OFF = 6.3e7
DEFAULT_HEAVY_T_ON = 7.3e7


class BlendedRate(Rate):
    r"""A weak rate that linearly blends a low-temperature rate with a
    high-temperature tabulated weak rate across a temperature interval
    :math:`[T_{\mathrm{off}}, T_{\mathrm{on}}]`.

    Following MESA (Paxton et al. 2015, Section 8.1), the blending
    fraction is

    .. math::

       \alpha(T) = \begin{cases}
           0 & T \le T_{\mathrm{off}} \\
           \frac{T - T_{\mathrm{off}}}{T_{\mathrm{on}} - T_{\mathrm{off}}}
               & T_{\mathrm{off}} < T < T_{\mathrm{on}} \\
           1 & T \ge T_{\mathrm{on}}
       \end{cases}

    and the blended weak rate is

    .. math::

       \lambda(T, \rho Y_e) = \alpha(T)\,\lambda_{\mathrm{tab}}(T, \rho Y_e)
           + (1 - \alpha(T))\,\lambda_{\mathrm{low}}(T, \rho Y_e).

    Default transition temperatures depend on the parent nucleus atomic
    number :math:`Z`:

    * :math:`Z < 26`: :math:`T_{\mathrm{off}} = 10^7\,\mathrm{K}`,
      :math:`T_{\mathrm{on}} = 2 \times 10^7\,\mathrm{K}`.
    * :math:`Z \ge 26`: :math:`T_{\mathrm{off}} = 6.3 \times 10^7\,\mathrm{K}`,
      :math:`T_{\mathrm{on}} = 7.3 \times 10^7\,\mathrm{K}`.

    Parameters
    ----------
    tabular_rate : TabularWeakRate
        The high-temperature tabulated weak rate.
    low_t_rate : ReacLibRate, StarLibRate, TemperatureTabularRate
        The low-temperature weak rate linking the same parent and
        daughter nuclei.
    T_off : float, optional
        Lower temperature bound (in K) at or below which only
        ``low_t_rate`` is used.  If ``None``, the default MESA value for
        the parent nucleus atomic number :math:`Z` is used.
    T_on : float, optional
        Upper temperature bound (in K) at or above which only
        ``tabular_rate`` is used.  If ``None``, the default MESA value
        for the parent nucleus atomic number :math:`Z` is used.
    description : str, optional
        An optional description added as a comment in generated code.

    """

    def __init__(self, tabular_rate, low_t_rate, *,
                 T_off=None, T_on=None, description=None):

        if not isinstance(tabular_rate, TabularWeakRate):
            raise TypeError("tabular_rate must be a TabularWeakRate")

        if not isinstance(low_t_rate,
                          (ReacLibRate, StarLibRate, TemperatureTabularRate)):
            raise TypeError(
                "low_t_rate must be a ReacLibRate, StarLibRate, or "
                "TemperatureTabularRate"
            )

        if len(tabular_rate.reactants) != 1 or len(tabular_rate.products) != 1:
            raise ValueError(
                "BlendedRate requires single-reactant, single-product weak rates"
            )

        if (tabular_rate.reactants != low_t_rate.reactants or
                tabular_rate.products != low_t_rate.products):
            raise ValueError(
                "tabular_rate and low_t_rate must have identical reactants "
                "and products"
            )

        if not low_t_rate.weak:
            raise ValueError("low_t_rate must be a weak rate")

        parent_Z = tabular_rate.reactants[0].Z
        if parent_Z < DEFAULT_LIGHT_Z_CUTOFF:
            default_T_off = DEFAULT_LIGHT_T_OFF
            default_T_on = DEFAULT_LIGHT_T_ON
        else:
            default_T_off = DEFAULT_HEAVY_T_OFF
            default_T_on = DEFAULT_HEAVY_T_ON

        self.T_off = float(default_T_off if T_off is None else T_off)
        self.T_on = float(default_T_on if T_on is None else T_on)

        if not (np.isfinite(self.T_off) and np.isfinite(self.T_on)):
            raise ValueError("T_off and T_on must be finite numbers")
        if self.T_off <= 0.0:
            raise ValueError("T_off must be positive")
        if self.T_on <= self.T_off:
            raise ValueError("T_on must be strictly greater than T_off")

        self.tabular_rate = tabular_rate
        self.low_t_rate = low_t_rate
        self.description = description

        super().__init__(reactants=list(tabular_rate.reactants),
                         products=list(tabular_rate.products),
                         weak_type=tabular_rate.weak_type,
                         label="blended")

        self.rate_eval_needs_tfactors = False
        self.rate_eval_needs_temp = True
        self.rate_eval_needs_logtemp = True
        self.rate_eval_needs_rho = True
        self.rate_eval_needs_rhoye = True
        self.rate_eval_needs_logrhoye = True
        self.rate_eval_needs_comp = True

        self._set_print_representation()

    @property
    def T9_off(self):
        r"""Lower blending temperature in units of :math:`10^9\,\mathrm{K}`."""
        return self.T_off / 1.0e9

    @property
    def T9_on(self):
        r"""Upper blending temperature in units of :math:`10^9\,\mathrm{K}`."""
        return self.T_on / 1.0e9

    def _set_screening(self):
        """Weak blended rates are not screened."""
        self.ion_screen = []
        self.screening_pairs = []

    def __hash__(self):
        return hash((self.tabular_rate, self.low_t_rate,
                     self.T_off, self.T_on))

    def __eq__(self, other):
        """Determine whether two BlendedRate objects are equal."""
        if not isinstance(other, BlendedRate):
            return False

        return (self.tabular_rate == other.tabular_rate and
                self.low_t_rate == other.low_t_rate and
                self.T_off == other.T_off and
                self.T_on == other.T_on)

    def __add__(self, other):
        raise NotImplementedError("addition not defined for blended rates")

    def __copy__(self):
        """Make a copy of the rate via copy.copy()."""
        cls = type(self)
        new = cls.__new__(cls)

        new.__dict__ = self.__dict__.copy()
        new.reactants = list(self.reactants)
        new.products = list(self.products)
        new.tabular_rate = copy.copy(self.tabular_rate)
        new.low_t_rate = copy.copy(self.low_t_rate)

        return new

    def get_child_rates(self):
        """Return the child rates that make up this blended rate.

        Returns
        -------
        list(Rate)

        """
        return [self.tabular_rate, self.low_t_rate]

    def alpha(self, T):
        r"""Evaluate the linear blending weight :math:`\alpha(T)`.

        Parameters
        ----------
        T : float
            Temperature in K.

        Returns
        -------
        float
            Weight in ``[0, 1]`` applied to ``tabular_rate``.

        """
        if T <= self.T_off:
            return 0.0
        if T >= self.T_on:
            return 1.0
        return float((T - self.T_off) / (self.T_on - self.T_off))

    def dalpha_dT(self, T):
        r"""Evaluate :math:`d\alpha/dT` (in :math:`\mathrm{K}^{-1}`).

        Parameters
        ----------
        T : float
            Temperature in K.

        Returns
        -------
        float

        """
        if self.T_off < T < self.T_on:
            return float(1.0 / (self.T_on - self.T_off))
        return 0.0

    def _low_t_log_eval(self, T, rho, comp):
        """Evaluate the natural log of the effective low-T rate (in 1/s)."""
        low_logs = np.atleast_1d(self.low_t_rate.log_eval(T, rho=rho, comp=comp))
        log_low = float(logsumexp(low_logs))
        if self.low_t_rate.use_ye_weighting:
            log_low += float(np.log(rho * comp.ye))
        return log_low

    def _low_t_eval(self, T, rho, comp):
        """Evaluate the effective low-T rate (in 1/s)."""
        r_low = float(self.low_t_rate.eval(T, rho=rho, comp=comp))
        if self.low_t_rate.use_ye_weighting:
            return r_low * rho * comp.ye
        return r_low

    def log_eval(self, T, *, rho=None, comp=None,
                 screen_func=None):
        """Evaluate the natural log of the blended reaction rate.

        Parameters
        ----------
        T : float
            The temperature (in K) to evaluate the rate at.
        rho : float
            The density (in g/cm^3) to evaluate the rate at.
        comp : Composition
            The composition to evaluate the rate with.
        screen_func : Callable
            Unused for weak rates since screening does not apply.

        Returns
        -------
        float

        """
        _ = screen_func

        if rho is None or comp is None:
            raise ValueError(
                "rho (density) and comp (Composition) need to be defined "
                "when evaluating BlendedRate"
            )

        if T <= self.T_off:
            return self._low_t_log_eval(T, rho, comp)
        if T >= self.T_on:
            return float(self.tabular_rate.log_eval(T, rho=rho, comp=comp))

        a = self.alpha(T)
        log_tab = float(self.tabular_rate.log_eval(T, rho=rho, comp=comp))
        log_low = self._low_t_log_eval(T, rho, comp)
        return float(logsumexp([np.log(a) + log_tab, np.log(1.0 - a) + log_low]))

    def eval(self, T, *, rho=None, comp=None,
             screen_func=None):
        """Evaluate the blended reaction rate (in 1/s).

        Parameters
        ----------
        T : float
            The temperature (in K) to evaluate the rate at.
        rho : float
            The density (in g/cm^3) to evaluate the rate at.
        comp : Composition
            The composition to evaluate the rate with.
        screen_func : Callable
            Unused for weak rates since screening does not apply.

        Returns
        -------
        float

        """
        _ = screen_func

        if rho is None or comp is None:
            raise ValueError(
                "rho (density) and comp (Composition) need to be defined "
                "when evaluating BlendedRate"
            )

        if T <= self.T_off:
            return self._low_t_eval(T, rho, comp)
        if T >= self.T_on:
            return float(self.tabular_rate.eval(T, rho=rho, comp=comp))

        a = self.alpha(T)
        r_tab = float(self.tabular_rate.eval(T, rho=rho, comp=comp))
        r_low = self._low_t_eval(T, rho, comp)
        return float(a * r_tab + (1.0 - a) * r_low)

    @need_state
    def get_nu_loss(self, state):
        r"""Evaluate the neutrino energy loss rate (in erg/s per nucleus).

        Because low-temperature library rates do not provide neutrino
        energy-loss tables, the neutrino loss scales with
        :math:`\alpha(T)` across the blending interval.

        Parameters
        ----------
        state : ThermoState
            Thermodynamic state ``(rho, T, comp)``.

        Returns
        -------
        float

        """
        a = self.alpha(state.T)
        if a == 0.0:
            return 0.0
        return float(a * self.tabular_rate.get_nu_loss(state))

    @need_state
    def get_drate_drhoye(self, state):
        r"""Evaluate :math:`\partial\lambda / \partial(\rho Y_e)`.

        Parameters
        ----------
        state : ThermoState
            Thermodynamic state ``(rho, T, comp)``.

        Returns
        -------
        float

        """
        a = self.alpha(state.T)

        dr_low_drhoye = 0.0
        if a < 1.0 and self.low_t_rate.use_ye_weighting:
            dr_low_drhoye = float(self.low_t_rate.eval(state.T,
                                                       rho=state.rho,
                                                       comp=state.comp))

        if a == 0.0:
            return dr_low_drhoye

        dr_tab_drhoye = float(self.tabular_rate.get_drate_drhoye(state))
        if a == 1.0:
            return dr_tab_drhoye

        return float(a * dr_tab_drhoye + (1.0 - a) * dr_low_drhoye)

    @need_state
    def eval_jacobian_term(self, state, y_i, *,
                           screen_func=None,
                           include_screening_comp_derivs=True):
        r"""Evaluate :math:`\partial\mathrm{flux} / \partial Y_i`.

        For a blended weak rate with flux
        :math:`\mathrm{flux} = Y(p)\,\lambda(T, \rho Y_e)`,

        .. math::

           \frac{\partial\mathrm{flux}}{\partial Y_i}
               = \delta_{ip}\,\lambda
                 + \rho Y(p)\,\frac{\partial\lambda}{\partial(\rho Y_e)}\,Z_i.

        Parameters
        ----------
        state : ThermoState
            Thermodynamic state ``(rho, T, comp)``.
        y_i : Nucleus
            The nucleus to differentiate with respect to.
        screen_func : Callable
            Unused for weak rates; accepted for interface consistency.
        include_screening_comp_derivs : bool
            Unused for weak rates; accepted for interface consistency.

        Returns
        -------
        float

        """
        explicit_term = super().eval_jacobian_term(
            state, y_i,
            screen_func=screen_func,
            include_screening_comp_derivs=include_screening_comp_derivs,
        )

        parent = self.reactants[0]
        Yp = state.comp[parent] / parent.A
        ye_term = state.rho * Yp * self.get_drate_drhoye(state)

        return explicit_term + ye_term * y_i.Z

    def plot(self, *, rho, comp, Tmin=None, Tmax=None,
             figsize=(8, 6), show_grid=True, npts=200):
        """Plot the blended rate alongside its low-T and tabular components.

        Parameters
        ----------
        rho : float
            Density (in g/cm^3) at which to evaluate the rate.
        comp : Composition
            Composition used to determine :math:`Y_e`.
        Tmin : float, optional
            Minimum temperature (in K) for the plot. Defaults to
            ``0.2 * T_off``.
        Tmax : float, optional
            Maximum temperature (in K) for the plot. Defaults to
            ``5.0 * T_on``.
        figsize : tuple, optional
            Figure width and height in inches.
        show_grid : bool, optional
            Whether to show a grid on the axes.
        npts : int, optional
            Number of temperature sample points.

        Returns
        -------
        matplotlib.figure.Figure

        """
        if Tmin is None:
            Tmin = 0.2 * self.T_off
        if Tmax is None:
            Tmax = 5.0 * self.T_on

        temps = np.logspace(np.log10(Tmin), np.log10(Tmax), npts)
        r_blend = np.array([self.eval(T, rho=rho, comp=comp) for T in temps])
        r_low = np.array([self._low_t_eval(T, rho, comp) for T in temps])
        r_tab = np.array([self.tabular_rate.eval(T, rho=rho, comp=comp) for T in temps])

        fig, ax = plt.subplots(figsize=figsize, constrained_layout=True)

        ax.loglog(temps, r_blend, label="blended", lw=2.0)
        ax.loglog(temps, r_low, "--", label=f"low-T ({self.low_t_rate.label})")
        ax.loglog(temps, r_tab, ":", label=f"tabular ({self.tabular_rate.label})")
        ax.axvspan(self.T_off, self.T_on, alpha=0.15, color="C2",
                   label="blending region")

        ax.set_xlabel(r"$T$ [K]")
        ax.set_ylabel(r"$\lambda$ [s$^{-1}$]")
        ax.set_title(fr"{self.pretty_string} ($\rho Y_e = {rho * comp.ye:.2e}$ g/cm$^3$)")
        ax.legend()

        if show_grid:
            ax.grid(ls=":")

        return fig

    def function_string_py(self):
        """Construct the python function that computes the blended rate.

        Returns
        -------
        str

        """
        args = py_rate_func_args(self, mode="definition")
        args_str = ", ".join(args)

        tab = self.tabular_rate
        low = self.low_t_rate
        p_raw = self.reactants[0].raw
        d_raw = self.products[0].raw

        fstring = ""
        fstring += "@numba.njit()\n"
        fstring += f"def {self.fname}({args_str}):\n"
        fstring += f"    # {self.rid}\n"
        if self.description:
            fstring += f"    # {self.description}\n"
        fstring += f"    T_off = {self.T_off!r}\n"
        fstring += f"    T_on = {self.T_on!r}\n\n"

        fstring += "    if T <= T_off:\n"
        fstring += f"        r_low = rate_eval.rates[RateIdx.{low.fname}]\n"
        if low.use_ye_weighting:
            fstring += f"        rate_eval.rates[RateIdx.{self.fname}] = rho * ye(Y) * r_low\n"
            if not self.removed:
                fstring += f"        rate_eval.dweak_ydot_dYe[j{p_raw}] -= rho * Y[j{p_raw}] * r_low\n"
                fstring += f"        rate_eval.dweak_ydot_dYe[j{d_raw}] += rho * Y[j{p_raw}] * r_low\n"
        else:
            fstring += f"        rate_eval.rates[RateIdx.{self.fname}] = r_low\n"

        fstring += "    elif T >= T_on:\n"
        fstring += f"        r_tab = rate_eval.rates[RateIdx.{tab.fname}]\n"
        fstring += f"        rate_eval.rates[RateIdx.{self.fname}] = r_tab\n"
        if not self.removed:
            fstring += f"        {tab.fname}_interpolator = TableInterpolator(*{tab.fname}_info)\n"
            fstring += f"        enu = {tab.fname}_interpolator.interpolate(log_rhoY, log_T, TableIndex.NU.value)\n"
            fstring += f"        egamma = {tab.fname}_interpolator.interpolate(log_rhoY, log_T, TableIndex.GAMMA.value)\n"
            fstring += f"        drate_drhoye = {tab.fname}_interpolator.interpolate_dlogrhoy(log_rhoY, log_T, TableIndex.RATE.value)\n"
            fstring += "        edot_nu = -10.0**enu\n"
            fstring += "        edot_gamma = 10.0**egamma\n"
            fstring += "        drate_drhoye = r_tab * drate_drhoye / (10.0**log_rhoY)\n"
            fstring += f"        rate_eval.enuc_weak += N_A * Y[j{p_raw}] * (edot_nu + edot_gamma)\n"
            fstring += f"        rate_eval.dweak_ydot_dYe[j{p_raw}] -= rho * Y[j{p_raw}] * drate_drhoye\n"
            fstring += f"        rate_eval.dweak_ydot_dYe[j{d_raw}] += rho * Y[j{p_raw}] * drate_drhoye\n"

        fstring += "    else:\n"
        fstring += "        alpha = (T - T_off) / (T_on - T_off)\n"
        fstring += f"        r_tab = rate_eval.rates[RateIdx.{tab.fname}]\n"
        fstring += f"        r_low = rate_eval.rates[RateIdx.{low.fname}]\n"
        if low.use_ye_weighting:
            fstring += "        r_low_eff = rho * ye(Y) * r_low\n"
            if not self.removed:
                fstring += "        dr_low_drhoye = r_low\n"
        else:
            fstring += "        r_low_eff = r_low\n"
            if not self.removed:
                fstring += "        dr_low_drhoye = 0.0\n"
        fstring += f"        rate_eval.rates[RateIdx.{self.fname}] = alpha * r_tab + (1.0 - alpha) * r_low_eff\n"
        if not self.removed:
            fstring += f"        {tab.fname}_interpolator = TableInterpolator(*{tab.fname}_info)\n"
            fstring += f"        enu = {tab.fname}_interpolator.interpolate(log_rhoY, log_T, TableIndex.NU.value)\n"
            fstring += f"        egamma = {tab.fname}_interpolator.interpolate(log_rhoY, log_T, TableIndex.GAMMA.value)\n"
            fstring += f"        dr_tab_drhoye = {tab.fname}_interpolator.interpolate_dlogrhoy(log_rhoY, log_T, TableIndex.RATE.value)\n"
            fstring += "        edot_nu = -10.0**enu\n"
            fstring += "        edot_gamma = 10.0**egamma\n"
            fstring += "        dr_tab_drhoye = r_tab * dr_tab_drhoye / (10.0**log_rhoY)\n"
            fstring += "        drate_drhoye = alpha * dr_tab_drhoye + (1.0 - alpha) * dr_low_drhoye\n"
            fstring += f"        rate_eval.enuc_weak += alpha * N_A * Y[j{p_raw}] * (edot_nu + edot_gamma)\n"
            fstring += f"        rate_eval.dweak_ydot_dYe[j{p_raw}] -= rho * Y[j{p_raw}] * drate_drhoye\n"
            fstring += f"        rate_eval.dweak_ydot_dYe[j{d_raw}] += rho * Y[j{p_raw}] * drate_drhoye\n"

        fstring += "\n"
        return fstring

    def function_string_cxx(self, dtype="double", specifiers="inline",
                            leave_open=False, extra_args=None):
        """Return a string containing the C++ function that computes
        the blended weak rate.

        Parameters
        ----------
        dtype : str
            The C++ datatype to use for all declarations.
        specifiers : str
            C++ specifiers to add before each function declaration
            (e.g. ``"inline"``).
        leave_open : bool
            If ``True``, leave the function unclosed (no trailing ``"}"``).
        extra_args : list, tuple, optional
            Additional argument declarations appended to the function
            signature.

        Returns
        -------
        str

        """
        args = cxx_rate_func_args(self, mode="definition", dtype=dtype)
        if extra_args:
            for arg in extra_args:
                args.append(arg)

        tab = self.tabular_rate
        low = self.low_t_rate
        tidx = tab.table_index_name
        p_idx = self.reactants[0].cindex()
        d_idx = self.products[0].cindex()

        fstring = "template <typename T>\n"
        fstring += f"{specifiers}\n"
        fstring += f"void rate_{self.fname}({', '.join(args)}) {{\n\n"
        fstring += f"    // {self.rid} (blended weak rate)\n\n"
        if self.description:
            fstring += f"    // {self.description}\n\n"

        if self.removed:
            fstring += "    amrex::ignore_unused(rho, Y);\n\n"
        else:
            fstring += "    amrex::ignore_unused(rho);\n\n"

        fstring += f"    constexpr {dtype} T_off = {self.T_off!r}_rt;\n"
        fstring += f"    constexpr {dtype} T_on = {self.T_on!r}_rt;\n"
        fstring += "    constexpr int do_T_derivatives = std::is_same_v<T, rate_derivs_t>;\n\n"

        # Regime 1: pure low-T rate
        fstring += "    if (temp <= T_off) {\n"
        fstring += f"        const {dtype} r_low = rate_eval.screened_rates(k_{low.fname});\n"
        if low.use_ye_weighting:
            fstring += f"        rate_eval.screened_rates(k_{self.fname}) = rhoy * r_low;\n"
        else:
            fstring += f"        rate_eval.screened_rates(k_{self.fname}) = r_low;\n"
        fstring += "        if constexpr (std::is_same_v<T, rate_derivs_t>) {\n"
        if low.use_ye_weighting:
            fstring += f"            rate_eval.dscreened_rates_dT(k_{self.fname}) = rhoy * rate_eval.dscreened_rates_dT(k_{low.fname});\n"
            if not self.removed:
                fstring += f"            rate_eval.dweak_ydot_dYe({p_idx}) -= rho * Y({p_idx}) * r_low;\n"
                fstring += f"            rate_eval.dweak_ydot_dYe({d_idx}) += rho * Y({p_idx}) * r_low;\n"
        else:
            fstring += f"            rate_eval.dscreened_rates_dT(k_{self.fname}) = rate_eval.dscreened_rates_dT(k_{low.fname});\n"
        fstring += "        }\n"

        # Regime 2: pure tabular weak rate
        fstring += "    } else if (temp >= T_on) {\n"
        fstring += "        weak_rate_t table_values{};\n"
        fstring += f"        tabular_evaluate<do_T_derivatives>({tidx}_meta, {tidx}_rhoy, {tidx}_temp, {tidx}_data,\n"
        fstring += "                                           log_rhoy, rhoy, log_temp, temp, table_values);\n\n"
        fstring += f"        rate_eval.screened_rates(k_{self.fname}) = table_values.rate;\n"
        fstring += "        if constexpr (std::is_same_v<T, rate_derivs_t>) {\n"
        fstring += f"            rate_eval.dscreened_rates_dT(k_{self.fname}) = table_values.drate_dT;\n"
        if not self.removed:
            fstring += f"            rate_eval.dweak_ydot_dYe({p_idx}) -= rho * Y({p_idx}) * table_values.drate_drhoye;\n"
            fstring += f"            rate_eval.dweak_ydot_dYe({d_idx}) += rho * Y({p_idx}) * table_values.drate_drhoye;\n"
            fstring += f"            rate_eval.denuc_weak_dY({p_idx}) += C::n_A * (table_values.enu + table_values.gamma);\n"
            fstring += f"            rate_eval.denuc_weak_dT += C::n_A * Y({p_idx}) * table_values.denu_dT;\n"
            fstring += f"            rate_eval.denuc_weak_dYe += C::n_A * rho * Y({p_idx}) * table_values.denu_drhoye;\n"
        fstring += "        }\n"
        if not self.removed:
            fstring += f"        rate_eval.enuc_weak += C::n_A * Y({p_idx}) * (table_values.enu + table_values.gamma);\n"

        # Regime 3: linear blend
        fstring += "    } else {\n"
        fstring += f"        constexpr {dtype} dalpha_dT = 1.0_rt / (T_on - T_off);\n"
        fstring += f"        const {dtype} alpha = (temp - T_off) * dalpha_dT;\n\n"
        fstring += "        weak_rate_t table_values{};\n"
        fstring += f"        tabular_evaluate<do_T_derivatives>({tidx}_meta, {tidx}_rhoy, {tidx}_temp, {tidx}_data,\n"
        fstring += "                                           log_rhoy, rhoy, log_temp, temp, table_values);\n\n"
        fstring += f"        const {dtype} r_low_raw = rate_eval.screened_rates(k_{low.fname});\n"
        if low.use_ye_weighting:
            fstring += f"        const {dtype} r_low = rhoy * r_low_raw;\n"
        else:
            fstring += f"        const {dtype} r_low = r_low_raw;\n"
        fstring += f"        rate_eval.screened_rates(k_{self.fname}) = alpha * table_values.rate + (1.0_rt - alpha) * r_low;\n\n"
        fstring += "        if constexpr (std::is_same_v<T, rate_derivs_t>) {\n"
        if low.use_ye_weighting:
            fstring += f"            const {dtype} dr_low_dT = rhoy * rate_eval.dscreened_rates_dT(k_{low.fname});\n"
        else:
            fstring += f"            const {dtype} dr_low_dT = rate_eval.dscreened_rates_dT(k_{low.fname});\n"
        fstring += f"            rate_eval.dscreened_rates_dT(k_{self.fname}) =\n"
        fstring += "                dalpha_dT * (table_values.rate - r_low) +\n"
        fstring += "                alpha * table_values.drate_dT + (1.0_rt - alpha) * dr_low_dT;\n"
        if not self.removed:
            if low.use_ye_weighting:
                fstring += f"            const {dtype} drate_drhoye = alpha * table_values.drate_drhoye + (1.0_rt - alpha) * r_low_raw;\n"
            else:
                fstring += f"            const {dtype} drate_drhoye = alpha * table_values.drate_drhoye;\n"
            fstring += f"            rate_eval.dweak_ydot_dYe({p_idx}) -= rho * Y({p_idx}) * drate_drhoye;\n"
            fstring += f"            rate_eval.dweak_ydot_dYe({d_idx}) += rho * Y({p_idx}) * drate_drhoye;\n"
            fstring += f"            rate_eval.denuc_weak_dY({p_idx}) += alpha * C::n_A * (table_values.enu + table_values.gamma);\n"
            fstring += f"            rate_eval.denuc_weak_dT += C::n_A * Y({p_idx}) * (dalpha_dT * (table_values.enu + table_values.gamma) + alpha * table_values.denu_dT);\n"
            fstring += f"            rate_eval.denuc_weak_dYe += alpha * C::n_A * rho * Y({p_idx}) * table_values.denu_drhoye;\n"
        fstring += "        }\n"
        if not self.removed:
            fstring += f"        rate_eval.enuc_weak += alpha * C::n_A * Y({p_idx}) * (table_values.enu + table_values.gamma);\n"
        fstring += "    }\n"

        if not leave_open:
            fstring += "}\n\n"

        return fstring
