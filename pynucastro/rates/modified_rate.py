"""Classes and methods for describing rates where one or more
properties have been modified from the original source.

"""

import copy
import math

import numpy as np

from pynucastro.rates.rate import (Rate, ThermoState, cxx_rate_func_args,
                                   py_rate_func_args)


class ModifiedRate(Rate):
    """A modified rate takes an original rate and changes some
    properties of it.  The evaluation of the original rate will still
    be used for the actual rate, but the modified rate can have a
    different products (and therefore Q value) or stoichiometric
    coefficients

    Parameters
    ----------
    original_rate : Rate
        the underlying rate we are evaluating numerically to get the
        number of reactions / sec (with suitable volume scalings)
    stoichiometry : dict(Nucleus)
        a custom set of coefficients to be used in the evolution
        equations dY(Nucleus)/dt.  If this is not set, then simply the
        count of each nucleus in the list of reactants and products
        will be used.
    new_reactants : list(Nucleus)
        a list of nuclei that should be used as the reactants of the
        modified rate, instead of the reactants from the original rate.
    new_products : list(Nucleus)
        a list of nuclei that should be used as the products of the
        modified rate, instead of the products from the original rate.
    update_screening : bool
        do we reset the screening pairs for this rate to reflect any
        new products or stoichiometry? or do we still screen based on
        the underlying rate?
    not_in_ydot_term : list(Nucleus)
        A list of nuclei that appear in ``reactants`` but should not
        contribute to the Y[nuc] scaling in the dY/dt term of the
        rate equations.  As an example, consider the sequence:
        He4(He3,γ)Be7(e-,ν)Li7(p,α)He4.  Here, He4, He3, and p are
        consumed, but if we want to model this using just the first
        rate in the sequence, then the dY/dt term is ρY(He3)Y(He4)λ,
        Even though p doesn't appear here, we still want to account
        for its consumption in dY(p)/dt.
    description : str
        a description of the rate sequence we are approximating.  This
        will be added as a comment to code outputs.
    rate_source: str
        the key to get the source information for the rate
        from rate_sources.csv.  This information is also used in the
        unique ``Rate.id``

    """

    def __init__(self, original_rate, *,
                 stoichiometry=None,
                 new_reactants=None, new_products=None,
                 update_screening=False,
                 not_in_ydot_term=None,
                 description=None,
                 rate_source=None):

        self.original_rate = original_rate
        self.update_screening = update_screening
        self.description = description

        if new_reactants is not None:
            reactants = new_reactants
        else:
            reactants = self.original_rate.reactants

        if new_products is not None:
            products = new_products
        else:
            products = self.original_rate.products

        super().__init__(reactants=reactants, products=products,
                         weak_type=self.original_rate.weak_type,
                         label="modified",
                         stoichiometry=stoichiometry,
                         not_in_ydot_term=not_in_ydot_term,
                         rate_source=rate_source)

        # right now we assume that if the original rate is screened,
        # then the modified rate should be too.
        if self.original_rate.screening_pairs:
            assert self.screening_pairs, "original_rate is screened, so the caller should be too"

        # set the function string args to be those of the original rate
        self.rate_eval_needs_tfactors = self.original_rate.rate_eval_needs_tfactors
        self.rate_eval_needs_temp = self.original_rate.rate_eval_needs_temp
        self.rate_eval_needs_rho = self.original_rate.rate_eval_needs_rho
        self.rate_eval_needs_comp = self.original_rate.rate_eval_needs_comp
        self.rate_eval_needs_logtemp = self.original_rate.rate_eval_needs_logtemp
        self.rate_eval_needs_rhoye = self.original_rate.rate_eval_needs_rhoye
        self.rate_eval_needs_logrhoye = self.original_rate.rate_eval_needs_logrhoye
        self.rate_eval_needs_pfcache = self.original_rate.rate_eval_needs_pfcache

        if self.original_rate.rate_comp_dependence:
            self.rate_comp_dependence = list(self.original_rate.rate_comp_dependence)

        self._set_print_representation()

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
        if self.stoichiometry:
            new.stoichiometry = dict(self.stoichiometry)
        if self.rate_comp_dependence is not None:
            new.rate_comp_dependence = list(self.rate_comp_dependence)

        # copy the original rate
        new.original_rate = copy.copy(self.original_rate)

        return new

    def _set_screening(self):
        """Determine if this rate is eligible for screening and the
        nuclei to use.  In this case, we either use the original rate
        or the modified rate, depending on the value of
        update_screening.

        """
        # ion_screen holds the list of reactants eligible for screening
        # empty list if there is only one eligible reactant
        self.ion_screen = []
        if self.update_screening:
            _reac = self.reactants
        else:
            _reac = self.original_rate.reactants
        nucz = [q for q in _reac if q.Z != 0]
        if len(nucz) > 1:
            nucz.sort(key=lambda x: (x.Z, x.A))
            self.ion_screen = nucz.copy()

        # Find screening_pairs
        self.screening_pairs = []
        self._set_screening_pairs()

    def get_child_rates(self):
        """Return the rate that this ModifiedRate depends on

        Returns
        -------
        list(Rate)

        """

        return [self.original_rate]

    def log_eval(self, T, *, rho=None, comp=None,
                 screen_func=None):
        """Evaluate natural log of reaction rates for the modified rate.
        This simply calls the evaluation of the underlying original rate.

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
        numpy.ndarray

        """

        # Evaluate original rate without screening
        # The modified rate can have a different set of reactants for screening
        log_rate = self.original_rate.log_eval(T, rho=rho, comp=comp, screen_func=None)

        # Apply screening correction
        log_scor = 0.0
        if screen_func is not None:
            if rho is None or comp is None:
                raise ValueError("rho (density) and comp (Composition) needs to be defined when applying electron screening.")
            state = ThermoState(rho=rho, T=T, comp=comp)
            log_scor = self.evaluate_screening(state, screen_func=screen_func)

        # To consider general cases, convert to 1D array
        log_rate = np.atleast_1d(log_rate)

        # Apply screening
        log_rate += log_scor

        return log_rate

    def eval_rate_comp_deriv(self, state, y_i, *, screen_func=None):
        """Evaluate ∂λ/∂Y_i for the modified rate by forwarding to the
        underlying original rate and applying this rate's screening
        factor if requested.

        Parameters
        ----------
        state : ThermoState
            ThermoState containing relevant thermodynamic information used to
            evaluate rates. It knows about (rho, T, composition).
        y_i : Nucleus
            the nucleus we are differentiating with respect to
        screen_func : Callable
            one of the screening functions from :py:mod:`pynucastro.screening`
            -- if provided, then the derivative will include the screening
            correction.

        Returns
        -------
        float

        """

        if not self.rate_comp_dependence or y_i not in self.rate_comp_dependence:
            return 0.0

        drate_dY = self.original_rate.eval_rate_comp_deriv(state, y_i,
                                                           screen_func=None)
        if screen_func is not None:
            log_scor = self.evaluate_screening(state, screen_func=screen_func)
            drate_dY *= math.exp(log_scor)

        return drate_dY

    def function_string_py(self):
        """Return a string containing the python function that
        computes the rate -- in this case it is the underlying
        original rate.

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
            fstring += f"    # represents the sequence: {self.description}\n\n"
        cargs = py_rate_func_args(self.original_rate, mode="call", screen_term_pass="log_scor")
        fstring += f"    {self.original_rate.fname}({', '.join(cargs)})\n"
        fstring += f"    rate_eval.rates[RateIdx.{self.fname}] = rate_eval.rates[RateIdx.{self.original_rate.fname}]\n"
        if self.rate_comp_dependence:
            for nuc in self.rate_comp_dependence:
                cidx = nuc.cindex()
                fstring += (f"    rate_eval.drate_{self.fname}_dY{cidx} = "
                            f"rate_eval.drate_{self.original_rate.fname}_dY{cidx}\n")
        fstring += "\n"
        return fstring

    def function_string_cxx(self, dtype="double", specifiers="inline",
                            leave_open=False, extra_args=()):
        """Return a string containing the C++ function that computes
        the rate.  For a ModifiedRate, this simply calls the
        corresponding function for the underlying original rate.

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
        fstring = "template <typename T>\n"
        fstring += f"{specifiers}\n"
        fstring += f"void rate_{self.fname}({', '.join(args)}) {{\n\n"

        # first we need to get all of the rates that make this up
        fstring += f"    // {self.rid} (calls the underlying rate)\n"
        if self.description:
            fstring += f"    // represents the sequence: {self.description}\n\n"

        cargs = cxx_rate_func_args(self.original_rate, mode="call")
        fstring += f"    rate_{self.original_rate.fname}({', '.join(cargs)});\n"

        fstring += f"    rate_eval.screened_rates(k_{self.fname}) = rate_eval.screened_rates(k_{self.original_rate.fname});\n"
        fstring += "    if constexpr (std::is_same_v<T, rate_derivs_t>) {\n"
        fstring += f"        rate_eval.dscreened_rates_dT(k_{self.fname}) = rate_eval.dscreened_rates_dT(k_{self.original_rate.fname});\n"
        if self.rate_comp_dependence:
            for nuc in self.rate_comp_dependence:
                cidx = nuc.cindex()
                fstring += (f"        rate_eval.drate_{self.fname}_dY{cidx} = "
                            f"rate_eval.drate_{self.original_rate.fname}_dY{cidx};\n")
        fstring += "    }\n"

        if not leave_open:
            fstring += "}\n\n"

        return fstring
