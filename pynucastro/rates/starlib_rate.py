"""Classes and methods for describing a reaction rate that is
tabulated in terms of and temperature.along with corresponding
uncertainties as per the StarLib Library

"""

import matplotlib.pyplot as plt
import numpy as np

from pynucastro.rates.rate import cxx_rate_func_args
from pynucastro.rates.temperature_tabular_rate import (TemperatureTabularRate,
                                                       TempTableInterpolator)


class StarLibRate(TemperatureTabularRate):
    """A rate whose temperature dependence and factor uncertainty are tabulated.
    Upon creation of an instance, rates at all tabulated log(T9) values are sampled.

    Parameters
    ----------
    log_t9_data : numpy.ndarray
        The temperature (in log(T / 1.e9 K)) where we tabulate the rate
    log_rate_data : numpy.ndarray
        The tabulated log(rate) data, N_A <σv>
    sigma_data : numpy.ndarray
        The tabulated log(uncertainty) data
    p : float
        deviate currently assigned to this rate

    Attributes
    ----------
    log_median_rate : numpy.ndarray
        A backup of the median rate, stored so we can resample

    """

    def __init__(self, log_t9_data, log_rate_data, sigma_data,
                 labelprops, p=0.0, label="starlib", **kwargs):

        #Read in labelprops and call super
        assert isinstance(labelprops, str)
        assert len(labelprops) == 5
        self.labelprops = labelprops

        rate_source = labelprops[0:4].strip()
        #Check for electron capture
        weak_type = ''
        use_ye_weighting = False
        if rate_source == 'ec':
            weak_type = "electron_capture"
            use_ye_weighting = True

        super().__init__(log_t9_data, log_rate_data, label=label,
                         rate_source=rate_source, weak_type=weak_type,
                         use_ye_weighting=use_ye_weighting,
                         **kwargs)

        #Set relevant flags
        self.weak = labelprops[4] == 'w' or rate_source == 'ec'
        self.derived_from_inverse = labelprops[4] == 'v'

        #Store data necessary for sampling
        self.sigma_data = sigma_data
        self.log_median_rates = log_rate_data.copy()

        #Redefine the Interpolator to reflect sampled rates
        self.p = p
        self.sample_data(p=p)

        #Ensure same number of data points in rate and sigma
        assert (len(self.log_median_rates) == len(self.sigma_data))

    def sample_data(self, p=0.0):
        """Sample rate as median_rate_data + p * sigma_data. Where p
        is a given gaussian deviate. Use sampled rates to overwrite
        interpolator.

        Parameters
        ----------
        p : float
            deviate for rate sampling
        """
        self.p = p

        #When no deviate is provided, rates are median values
        sampled = self.log_median_rates.copy()

        if p != 0.0:
            sampled += p*self.sigma_data

        #Rewrite interpolator
        self.log_rate_data = sampled
        self.interpolator = TempTableInterpolator(self.log_t9_data, sampled)

    def __eq__(self, other):
        """Determine whether two Rate objects are equal.  They are
        equal if they contain identical reactants and products.

        """

        if not isinstance(other, StarLibRate):
            return False

        return (self.reactants == other.reactants and
                self.products == other.products and
                self.weak_type == other.weak_type)

    def __hash__(self):
        return hash((tuple(self.reactants), tuple(self.products), self.weak_type))

    def function_string_cxx(self, dtype="double", specifiers="inline",
                            leave_open=False, extra_args=None):
        """Return a string containing the C++ function that computes
        the rate, taking into account the uncertainty.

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
        extra_args : list, tuple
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

        fstring = ""
        fstring += "template <typename T>\n"
        fstring += f"{specifiers}\n"
        fstring += f"void rate_{self.fname}({', '.join(args)}) {{\n\n"
        fstring += f"    // {self.rid}\n\n"
        fstring += f"    {dtype} rate{{}}, drate_dT{{}};\n"

        # pylint: enable=duplicate-code
        fstring += "    // our rate is exp(μ + pσ + h)\n"
        fstring += "    // where μ = median rate, p = Gaussian random #,\n"
        fstring += "    //       σ = uncertainty, h = screening potential\n"
        fstring += "    constexpr int do_T_derivatives = std::is_same_v<T, rate_derivs_t>;\n"
        fstring += "    auto [_mu, _dmu_dlogT9] = interp_net::monotone_1d_interp<do_T_derivatives>(\n"
        fstring += "                                          tfactors.lnT9,\n"
        fstring += f"                                          {self.fname}_data::log_t9,\n"
        fstring += f"                                          {self.fname}_data::log_rate);\n"
        fstring += f"    auto p = Rates::get_p_random<k_{self.fname}>();\n"
        fstring += "    auto [_sigma, _dsigma_dlogT9] = interp_net::monotone_1d_interp<do_T_derivatives>(\n"
        fstring += "                                                 tfactors.lnT9,\n"
        fstring += f"                                                 {self.fname}_data::log_t9,\n"
        fstring += f"                                                 {self.fname}_data::sigma_rate);\n"
        if self.screening_pairs:
            fstring += "    rate = std::exp(_mu + p * _sigma + log_scor);\n"
        else:
            fstring += "    rate = std::exp(_mu + p * _sigma);\n"
        fstring += "    // we found dlog(rate)/dlog(T9)\n"
        fstring += "    if constexpr (std::is_same_v<T, rate_derivs_t>) {\n"
        if self.screening_pairs:
            fstring += f"        {dtype} dlog_rate_dT = tfactors.T9i * 1.e-9_rt * (_dmu_dlogT9 + p * _dsigma_dlogT9) + dlog_scor_dT;\n"
        else:
            fstring += f"        {dtype} dlog_rate_dT = tfactors.T9i * 1.e-9_rt * (_dmu_dlogT9 + p * _dsigma_dlogT9);\n"
        fstring += "        drate_dT = rate * dlog_rate_dT;\n"
        fstring += "    }\n"

        fstring += f"    rate_eval.screened_rates(k_{self.fname}) = rate;\n"
        fstring += "    if constexpr (std::is_same_v<T, rate_derivs_t>) {\n"
        fstring += f"        rate_eval.dscreened_rates_dT(k_{self.fname}) = drate_dT;\n"
        fstring += "    }\n"

        if not leave_open:
            fstring += "}\n\n"

        return fstring

    def plot(self, *, Tmin=None, Tmax=None, figsize=(6, 6),
             show_grid=True, npts=100, sigma=3, color='r',
             rho=None, comp=None, screen_func=None):
        """Plot the rate as a function of temperature.

        Parameters
        ----------
        Tmin : float
            minimum temperature for the plot
        Tmax : float
            maximum temperature for the plot
        figsize : tuple
            the horizontal, vertical size (in inches) for the plot
        show_grid : bool
            do we show a grid in the axes for major ticks
        npts : int
            number of points used for sampling the rate
        sigma : int
            number of standard deviations to plot
        color : :py:data:`matplotlib.typing.ColorType`
            Color of rate variations. Any valid Matplotlib color format
            is compatible.
        rho : float
            the density to evaluate the screening effect.
        comp : float
            the composition (of type
            :py:class:`Composition <pynucastro.nucdata.composition.Composition>`)
            to evaluate the screening effect.
        screen_func : Callable
            one of the screening functions from :py:mod:`pynucastro.screening`
            -- if provided, then the rate will include the screening correction.

        Returns
        -------
        matplotlib.figure.Figure

        """

        # To plot this rate's variation we will have to sample it at certain
        # chosen p. This will corrupt the rate's intended sampling. Store
        # current p and restore it after plotting.
        original_p = self.p

        fig, ax = plt.subplots(figsize=figsize, constrained_layout=True)

        if Tmin is None:
            Tmin = self.table_Tmin
        if Tmax is None:
            Tmax = self.table_Tmax

        # Plot tabular data within plotting range
        T_data = np.exp(self.log_t9_data) * 1e9
        rate_data = np.exp(self.log_median_rates)
        mask = (T_data >= Tmin) & (T_data <= Tmax)

        ax.plot(T_data[mask], rate_data[mask],
                marker='o', markersize=3, color='k', zorder=10,
                linestyle="none", label="Tabular Median Data")

        temps = np.logspace(np.log10(Tmin), np.log10(Tmax), npts)
        rates = {}

        for p in range(-sigma, sigma+1):
            #sample rates at current p
            rates[p] = np.zeros_like(temps)
            self.sample_data(p=p)

            for n, T in enumerate(temps):
                rates[p][n] = self.eval(T, rho=rho, comp=comp, screen_func=screen_func)

        ax.loglog(temps, rates[0][:], color='k', lw=0.8, alpha=1.0, zorder=1)

        idx = 1
        while idx <= sigma:
            ax.fill_between(temps, rates[-idx][:], rates[-idx+1][:], color=color,
                            alpha=1.0 / (0.5 + idx), label=f"{idx}σ", zorder=0)
            ax.fill_between(temps, rates[idx][:], rates[idx-1][:], color=color,
                            alpha=1.0 / (0.5 + idx), zorder=0)
            idx += 1

        ax.set_xlabel(r"$T [K]$")
        if self.dens_exp == 0:
            ax.set_ylabel(r"$\tau$")
        elif self.dens_exp == 1:
            ax.set_ylabel(r"$N_A \langle \sigma v\rangle$")
        elif self.dens_exp == 2:
            ax.set_ylabel(r"$N_A^2 \langle n_a n_b n_c v\rangle$")

        ax.set_title(fr"{self.pretty_string}")
        ax.legend()
        if show_grid:
            ax.grid(ls=":")

        #restore original sampling
        self.sample_data(p=original_p)

        return fig
