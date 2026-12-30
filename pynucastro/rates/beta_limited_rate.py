"""Classes and method for describing effective rates that can be
limited by a beta waiting point in the sequence.

"""

import copy

import numpy as np

from pynucastro.nucdata import Nucleus
from pynucastro.rates.rate import Rate, cxx_rate_func_args, py_rate_func_args
from pynucastro.rates.reaclib_rate import ReacLibRate
from pynucastro.rates.starlib_rate import StarLibRate
from pynucastro.rates.temperature_tabular_rate import TemperatureTabularRate


class BetaLimitedRate(Rate):
    """A beta-limited rate represents a sequence that at low
    temperature follows the behavior of the underlying rate but at
    high temperature, one or more beta-decays limit the sequence,
    effectively capping the rate.

    An example is the CNO cycle sequence: N14(p,γ)O15(β+)N15.  At low
    temperatures, N14(p,γ)O15 is the limiting rate, but at higher
    temperatures, O15(β+)N15 becomes the waiting point.  So we want to
    cap this rate at the rate for that decay.  Additionally, for hot-CNO,
    we'll have to wait on O14(β+)N14, so we accept a list of weak rates
    and compute the total waiting time from the sequence as the cap.

    Note: a ``BetaLimitedRate`` does not change the products or
    stoichiometry.  It is essentially just a wrapper around a rate
    that provides a cap to the reaction rate.  The idea is that
    a ``BetaLimitedRate`` can be composed with a ``ModifiedRate``
    or ``BranchedRate`` as needed to do more complex operations.

    Parameters
    ----------
    underlying_rate : Rate
        the underlying rate we are evaluating numerically to get the
        number of reactions / sec if there were no beta-limiting.
    beta_limiting_rates : list(Rate)
    description : str
        a description of the rate sequence we are approximating.  This
        will be added as a comment to code outputs.

    """

    def __init__(self, underlying_rate, beta_limiting_rates, *,
                 limiter_nucleus, description=None):

        self.underlying_rate = underlying_rate

        if not isinstance(beta_limiting_rates, (list, tuple)):
            beta_limiting_rates = list(beta_limiting_rates)
        self.beta_limiting_rates = beta_limiting_rates

        self.limiter_nucleus = Nucleus.cast(limiter_nucleus)
        self.description = description

        # we expect an unmodified rate as the underlying rate
        assert isinstance(underlying_rate,
                          (ReacLibRate, StarLibRate, TemperatureTabularRate))

        # we also assume that the underlying rate is a two-body
        # reaction, whose flux will take the form F =
        # ρY(ξ)Y(X)λ_{X(ξ,γ)}
        assert underlying_rate.dens_exp == 1

        # also make sure that limiter nucleus is a reactant of the
        # underlying rate
        assert self.limiter_nucleus in underlying_rate.reactants

        # make sure that the beta-limiting rates are weak rates
        assert all(r.weak_type in ["beta_pos", "beta_neg"]
                   for r in beta_limiting_rates)

        # the reactants and products are the same as the underlying
        # rate
        reactants = self.underlying_rate.reactants
        products = self.underlying_rate.products

        super().__init__(reactants=reactants, products=products,
                         label="betalimited")

        # we will need composition to be able to compare rates
        self.rate_eval_needs_rho = True
        self.rate_eval_needs_comp = True

        self.rate_eval_needs_tfactors = False

        # the beta-limited cap introduces an explicit 1 / Y(limiter_nucleus) dependence
        self.rate_comp_dependence = [self.limiter_nucleus]

        self._set_print_representation()

    def _set_screening(self):
        # the individual rates are screened -- we don't screen the combination of them
        self.ion_screen = []
        self.screening_pairs = []

    def __copy__(self):
        """Make a copy of the rate via copy.copy().  This is mostly
        shallow except for a few attributes to address some mutability
        issues

        """

        cls = type(self)
        new = cls.__new__(cls)

        # shallow copy everything
        new.__dict__ = self.__dict__.copy()

        # override some shallow copies
        new.reactants = list(self.reactants)
        new.products = list(self.products)
        if self.rate_comp_dependence is not None:
            new.rate_comp_dependence = list(self.rate_comp_dependence)

        # copy the original rate
        new.underlying_rate = copy.copy(self.underlying_rate)

        # and the beta rates
        new.beta_limiting_rates = [copy.copy(r)
                                   for r in self.beta_limiting_rates]

        return new

    def get_child_rates(self):
        """Return a list of all of the rates that are used in this
        approximation.

        Returns
        -------
        list(Rate)

        """
        return [self.underlying_rate, *self.beta_limiting_rates]

    def log_eval(self, T, *, rho=None, comp=None,
                 screen_func=None):
        """Evaluate the natural log of reaction rate for the
        beta-limited rate.

        Parameters
        ----------
        T : float
            the temperature to evaluate the rate at
        rho : float
            the density to evaluate screening effects at.
        comp : float
            the composition (of type
            :py:class:`Composition <pynucastro.nucdata.composition.Composition>`)
            to evaluate screening effects with.
        screen_func : Callable
            one of the screening functions from :py:mod:`pynucastro.screening`
            -- if provided, then the rate will include screening correction.

        Returns
        -------
        float

        """

        return np.log(self.eval(T, rho=rho, comp=comp,
                                screen_func=screen_func))

    def _eval_with_comp_deriv(self, T, *, rho=None, comp=None,
                              screen_func=None):
        """Evaluate the beta-limited rate and its explicit derivative
        with respect to ``Y(limiter_nucleus)``.

        When ``rho * Y_limiter > 0`` and
        ``r0 * rho * Y_limiter >= lambda_beta_tot``, the beta-limited
        branch is selected, giving
        ``rate = lambda_beta_tot / (rho * Y_limiter)`` and
        ``drate_dY = -rate / Y_limiter``.  Otherwise (including when
        ``Y_limiter <= 0``), the uncapped branch is selected, giving
        ``rate = r0`` and ``drate_dY = 0.0``.

        Returns
        -------
        tuple(float, float)
            ``(rate, drate_dY_limiter)``

        """

        if rho is None or comp is None:
            raise ValueError("density and composition need to be provided for beta-limited rate evaluation")

        # evaluate the underlying rate -- this will just be
        # N_A <σv>
        r0 = self.underlying_rate.eval(T, rho=rho, comp=comp,
                                       screen_func=screen_func)

        # evaluate the beta-limiting effective rate
        lambdas = [rate.eval(T, rho=rho, comp=comp)
                   for rate in self.beta_limiting_rates]

        # sequential beta waiting times add.
        lambda_beta_tot = 1.0 / sum(1.0 / lam for lam in lambdas)

        # the limiter reactant in the underlying rate reaction
        Y_limiter = comp.get_molar()[self.limiter_nucleus]
        rho_Y_limiter = rho * Y_limiter

        # the core idea here is that the underlying rate flux is evaluated
        # as F = ρY(ξ)Y(X)λ_{X(ξ,γ)} and the β-limiting rate is evaluated
        # simply as F = Y(X)λ_β, and for the final rate, we want
        # F = ρY(ξ)Y(X) min{λ_{X(ξ,γ)}, λ_β/(ρY(ξ))}.
        # Guard against Y_limiter <= 0 to avoid dividing by zero; at the
        # exact equality r0 * rho * Y_limiter == lambda_beta_tot we
        # consistently select the beta-limited branch across all backends.
        if rho_Y_limiter > 0.0 and r0 * rho_Y_limiter >= lambda_beta_tot:
            rate = lambda_beta_tot / rho_Y_limiter
            drate_dY = -rate / Y_limiter
            return rate, drate_dY

        return r0, 0.0

    def eval(self, T, *, rho=None, comp=None,
             screen_func=None):
        """Evaluate the beta-limited rate.

        Parameters
        ----------
        T : float
            the temperature to evaluate the rate at
        rho : float
            the density to evaluate screening effects at.
        comp : float
            the composition (of type
            :py:class:`Composition <pynucastro.nucdata.composition.Composition>`)
            to evaluate screening effects with.
        screen_func : Callable
            one of the screening functions from :py:mod:`pynucastro.screening`
            -- if provided, then the rate will include screening correction.

        Returns
        -------
        float

        """

        rate, _ = self._eval_with_comp_deriv(T, rho=rho, comp=comp,
                                             screen_func=screen_func)
        return rate

    def eval_rate_comp_deriv(self, state, y_i, *, screen_func=None):
        """Evaluate ∂λ/∂Y_i for the beta-limited rate with respect to
        its explicit dependence on ``Y(limiter_nucleus)``.

        When the rate is beta-limited (``rho * Y_limiter > 0`` and
        ``r0 * rho * Y_limiter >= lambda_beta_tot``), this returns
        ``-lambda_beta_tot / (rho * Y_limiter**2)``.  Otherwise (in the
        uncapped regime or when ``Y_limiter <= 0``), it returns ``0.0``.

        Parameters
        ----------
        state : ThermoState
            ThermoState containing relevant thermodynamic information used to
            evaluate rates. It knows about (rho, T, composition).
        y_i : Nucleus
            the nucleus we are differentiating with respect to
        screen_func : Callable
            one of the screening functions from :py:mod:`pynucastro.screening`
            -- if provided, then the underlying rate evaluation will include
            the screening correction.

        Returns
        -------
        float

        """

        if y_i != self.limiter_nucleus:
            return 0.0

        _, drate_dY = self._eval_with_comp_deriv(state.T, rho=state.rho,
                                                 comp=state.comp,
                                                 screen_func=screen_func)
        return drate_dY

    def function_string_py(self):
        """Return a string containing the python function that
        computes the rate -- in this case it is the underlying rate
        limited by the total waiting time of the beta rates

        Returns
        -------
        str

        """

        args = py_rate_func_args(self, mode="definition")
        args_str = ", ".join(args)

        fstring = ""
        fstring += "@numba.njit()\n"
        fstring += f"def {self.fname}({args_str}):\n"
        fstring += f"    # {self.rid}\n"
        if self.description:
            fstring += f"    # represents the beta-limiting: {self.description}\n\n"
        fstring += f"    Y_limiter = Y[j{self.limiter_nucleus.raw}]\n"
        fstring += f"    r0 = rate_eval.rates[RateIdx.{self.underlying_rate.fname}]\n"
        fstring += "    lambda_beta_tot = 0.0\n"
        for lam in self.beta_limiting_rates:
            fstring += f"    lambda_beta_tot += 1.0 / rate_eval.rates[RateIdx.{lam.fname}]\n"
        fstring += "    lambda_beta_tot = 1.0 / lambda_beta_tot\n\n"
        fstring += "    rho_Y_limiter = rho * Y_limiter\n"
        fstring += "    if rho_Y_limiter > 0.0 and r0 * rho_Y_limiter >= lambda_beta_tot:\n"
        fstring += "        limited_rate = lambda_beta_tot / rho_Y_limiter\n"
        fstring += "        drate_dY = -limited_rate / Y_limiter\n"
        fstring += "    else:\n"
        fstring += "        limited_rate = r0\n"
        fstring += "        drate_dY = 0.0\n"
        fstring += f"    rate_eval.rates[RateIdx.{self.fname}] = limited_rate\n"
        fstring += f"    rate_eval.drate_{self.fname}_dY{self.limiter_nucleus.cindex()} = drate_dY\n\n"
        return fstring

    def function_string_cxx(self, dtype="double", specifiers="inline",
                            leave_open=False, extra_args=None):
        """Return a string containing the C++ function that computes
        the approximate rate

        Parameters
        ----------
        dtype : str
            The C++ datatype to use for all declarations
        specifiers : str
            C++ specifiers to add before each function declaration
            (i.e. "inline")
        leave_open : bool
            If ``true``, then we leave the function unclosed (no "}"
            at the end).  This can allow additional functions to add
            to this output.
        extra_args : list(str)
            A list of strings representing additional arguments that
            should be appended to the argument list when defining the
            function interface.

        Returns
        -------
        str

        """

        args = cxx_rate_func_args(self, mode="definition", dtype=dtype)
        if extra_args:
            for arg in extra_args:
                args.append(arg)

        fstring = "template <typename T>\n"
        fstring += f"{specifiers}\n"
        fstring += f"void rate_{self.fname}({', '.join(args)}) {{\n\n"
        fstring += f"    // {self.rid} (beta-limited rate)\n\n"
        if self.description:
            fstring += f"    // represents the beta-limiting: {self.description}\n\n"

        fstring += f"    {dtype} rate{{}};\n"

        fstring += "    // get the molar fraction of the species we care about\n"
        fstring += f"    {dtype} Y_limiter = Y(Species::{self.limiter_nucleus.cindex()});\n"

        # get the main rate and compute the beta limiting timescale
        fstring += f"    {dtype} r0 = rate_eval.screened_rates(k_{self.underlying_rate.fname});\n"
        fstring += f"    {dtype} lambda_beta_tot = 0.0_rt;\n"
        for lam in self.beta_limiting_rates:
            fstring += f"    lambda_beta_tot += 1.0_rt / rate_eval.screened_rates(k_{lam.fname});\n"
        fstring += "    lambda_beta_tot = 1.0_rt / lambda_beta_tot;\n"
        fstring += f"    {dtype} rho_Y_limiter = rho * Y_limiter;\n"
        fstring += "    bool is_limited = (rho_Y_limiter > 0.0_rt) && (r0 * rho_Y_limiter >= lambda_beta_tot);\n"
        fstring += "    if (is_limited) {\n"
        fstring += "        rate = lambda_beta_tot / rho_Y_limiter;\n"
        fstring += "    } else {\n"
        fstring += "        rate = r0;\n"
        fstring += "    }\n"
        fstring += f"    rate_eval.screened_rates(k_{self.fname}) = rate;\n"

        fstring += "    if constexpr (std::is_same_v<T, rate_derivs_t>) {\n"
        fstring += f"        {dtype} drate_dT{{}};\n"
        fstring += f"        {dtype} drate_dY{{}};\n"
        fstring += "        if (is_limited) {\n"
        fstring += "            drate_dT = 0.0_rt;\n"
        for lam in self.beta_limiting_rates:
            fstring += f"            drate_dT += rate_eval.dscreened_rates_dT(k_{lam.fname}) / amrex::Math::powi<2>(rate_eval.screened_rates(k_{lam.fname}));\n"
        fstring += "            // note: rate already has a 1 / (ρY) scaling, so multiplying by rate to get the lambda_beta_tot brings in one too many\n"
        fstring += "            drate_dT *= amrex::Math::powi<2>(rate) * rho_Y_limiter;\n"
        fstring += "            drate_dY = -rate / Y_limiter;\n"
        fstring += "        } else {\n"
        fstring += f"            drate_dT = rate_eval.dscreened_rates_dT(k_{self.underlying_rate.fname});\n"
        fstring += "            drate_dY = 0.0_rt;\n"
        fstring += "        }\n"
        fstring += f"        rate_eval.dscreened_rates_dT(k_{self.fname}) = drate_dT;\n"
        fstring += f"        rate_eval.drate_{self.fname}_dY{self.limiter_nucleus.cindex()} = drate_dY;\n"
        fstring += "    }\n"

        if not leave_open:
            fstring += "}\n\n"

        return fstring
