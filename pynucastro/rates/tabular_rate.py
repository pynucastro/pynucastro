"""Classes and methods for describing a reaction rate that is
tabulated in terms of electron density and temperature.

"""

import re
import warnings
from enum import Enum
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import pynucastro.numba_util as numba
from pynucastro.nucdata import Nucleus, UnsupportedNucleus
from pynucastro.numba_util import jitclass
from pynucastro.rates.files import RateFileError, _find_rate_file
from pynucastro.rates.rate import (Rate, cxx_rate_func_args, need_state,
                                   py_rate_func_args)


class TableIndex(Enum):
    """An enum-like container for indexing the electron-capture
    tables.

    """

    RHOY = 0
    T = 1
    MU = 2
    DQ = 3
    VS = 4
    RATE = 5
    NU = 6
    GAMMA = 7


@jitclass([
    ('data', numba.float64[:, :]),
    ('table_rhoy_lines', numba.int32),
    ('table_temp_lines', numba.int32),
    ('rhoy', numba.float64[:]),
    ('temp', numba.float64[:])
])
class TableInterpolator:
    """A class that holds a pointer to the table data and
    methods that allow us to interpolate a variable

    Parameters
    ----------
    table_rhoy_lines : int
        the number of the (ρ Y_e) values where the rate is tabulated
    table_temp_lines : int
        the number of T values where the rate is tabulated
    table_data : numpy.ndarray
        a 2D array giving the tabulated rate data of the form (index,
        component) where index is a 1D flattened representation of
        (rhoY, T).

    """

    def __init__(self, table_rhoy_lines, table_temp_lines, table_data):

        self.data = table_data
        self.table_rhoy_lines = table_rhoy_lines
        self.table_temp_lines = table_temp_lines

        # for easy indexing, store a 1-d array of T and rhoy
        self.rhoy = self.data[::self.table_temp_lines, TableIndex.RHOY.value]
        self.temp = self.data[0:self.table_temp_lines, TableIndex.T.value]

    def _get_logT_idx(self, logt0):
        """Find the index into the temperatures such that T[i] <= t0 < T[i+1].
        We return i here, corresponding to the lower value.

        Note: we work in terms of log10()

        Parameters
        ----------
        logt0 : float
            log10(temperature) to interpolate at

        Returns
        -------
        int

        """

        max_idx = len(self.temp) - 1
        idx = np.searchsorted(self.temp, logt0, side="right") - 1
        return max(0, min(idx, max_idx - 1))

    def _get_logrhoy_idx(self, logrhoy0):
        """Return the index into rhoY such that rhoY[i] <= rhoy0 < rhoY[i+1].
        We return i here, corresponding to the lower value.

        Note: we work in terms of log10()

        Parameters
        ----------
        logrhoy0 : float
            log10(ρ Y_e) to interpolate at

        Returns
        -------
        int

        """

        max_idx = len(self.rhoy) - 1
        idx = np.searchsorted(self.rhoy, logrhoy0, side="right") - 1
        return max(0, min(idx, max_idx - 1))

    def _rhoy_T_to_idx(self, irhoy, jtemp):
        """Given a pair (irhoy, jtemp) into the table, return the 1D
        index into the underlying data array assuming row-major
        ordering

        Parameters
        ----------
        irhoy : int
            the index in the (ρ Y_e) dimension
        ijtemp : int
            the index into the T dimension

        Returns
        -------
        int

        """

        return irhoy * self.table_temp_lines + jtemp

    def _interpolate_1d(self, xi, fhi, flo, xlo, xhi):
        """Find the data value at xi via linear interpolation between
        points (xlo, flo) and (xhi, fhi).

        """

        f = flo + (fhi - flo) * (xi - xlo) / (xhi - xlo)
        return f

    def interpolate(self, logrhoy, logT, component):
        """Given logrhoy and logT, do bilinear interpolation to
        find the value of the data component in the table

        Parameters
        ----------
        logrhoy : float
            log10(ρ Y_e) to interpolate at
        logT : float
            log10(T) to interpolate at
        component : int
            the component from the data table we are interpolating.
            This should correspond to a :py:class:`TableIndex` component.

        Returns
        -------
        float

        """

        # find the T and rhoY in the data table corresponding to the
        # lower left

        irhoy = self._get_logrhoy_idx(logrhoy)
        jT = self._get_logT_idx(logT)

        # note: rhoy and T are already stored as log

        dlogrhoy = self.rhoy[irhoy+1] - self.rhoy[irhoy]
        dlogT = self.temp[jT+1] - self.temp[jT]

        # get the data at the 4 points

        idx = self._rhoy_T_to_idx(irhoy, jT)
        f_ij = self.data[idx, component]

        idx = self._rhoy_T_to_idx(irhoy+1, jT)
        f_ip1j = self.data[idx, component]

        idx = self._rhoy_T_to_idx(irhoy, jT+1)
        f_ijp1 = self.data[idx, component]

        idx = self._rhoy_T_to_idx(irhoy+1, jT+1)
        f_ip1jp1 = self.data[idx, component]

        logrhoy_clamped = max(self.rhoy.min(), min(logrhoy, self.rhoy.max()))
        logT_clamped = max(self.temp.min(), min(logT, self.temp.max()))

        u = (logrhoy_clamped - self.rhoy[irhoy]) / dlogrhoy
        v = (logT_clamped - self.temp[jT]) / dlogT

        E = f_ij
        C = f_ijp1 - f_ij
        B = f_ip1j - f_ij
        A = f_ip1jp1 - f_ip1j - f_ijp1 + f_ij

        return A * u * v + B * u + C * v + E

    def interpolate_dlogrhoy(self, logrhoy, logT, component):
        """Given logrhoy and logT, compute the derivative, ∂log(q)/∂log(ρY_e)
        of component q from the data table.  This is done by differentiating
        the bilinear interpolant.

        Parameters
        ----------
        logrhoy : float
            log10(ρ Y_e) to interpolate at
        logT : float
            log10(T) to interpolate at
        component : int
            the component from the data table we are interpolating.
            This should correspond to a :py:class:`TableIndex` component.

        Returns
        -------
        float

        """

        # Interpolated rate should be constant outside the density table
        if logrhoy < self.rhoy.min() or logrhoy > self.rhoy.max():
            return 0.0

        # find the T and rhoY in the data table corresponding to the
        # lower left

        irhoy = self._get_logrhoy_idx(logrhoy)
        jT = self._get_logT_idx(logT)

        # note: rhoy and T are already stored as log

        dlogrhoy = self.rhoy[irhoy+1] - self.rhoy[irhoy]

        # get the data at the 4 points

        idx = self._rhoy_T_to_idx(irhoy, jT)
        f_ij = self.data[idx, component]

        idx = self._rhoy_T_to_idx(irhoy+1, jT)
        f_ip1j = self.data[idx, component]

        idx = self._rhoy_T_to_idx(irhoy, jT+1)
        f_ijp1 = self.data[idx, component]

        idx = self._rhoy_T_to_idx(irhoy+1, jT+1)
        f_ip1jp1 = self.data[idx, component]

        dlogr_dlogrhoy_j = (f_ip1j - f_ij) / dlogrhoy
        dlogr_dlogrhoy_jp1 = (f_ip1jp1 - f_ijp1) / dlogrhoy

        return self._interpolate_1d(logT, dlogr_dlogrhoy_jp1, dlogr_dlogrhoy_j,
                                    self.temp[jT], self.temp[jT+1])


class TabularWeakRate(Rate):
    """A rate tabulated in terms of log10(ρ Y_e) and log10(T).

    Parameters
    ----------
    rfile : str, pathlib.Path, io.StringIO
        the file containing the data table

    """

    def __init__(self, rfile=None):

        self.rfile_path = None
        self.rfile_name = None

        if isinstance(rfile, (str, Path)):
            rfile = Path(rfile)
            self.rfile_name = rfile.name
            self.rfile_path = _find_rate_file(rfile)

        # Some initialization
        # weak_type, reactants and products will be updated in _read_from_file
        self.weak_type = ""
        self.reactants = []
        self.products = []

        self._read_from_file(self.rfile_path)

        super().__init__(reactants=self.reactants, products=self.products,
                         weak_type=self.weak_type,
                         rate_source=self.rfile_path.parent.name,
                         label="weaktab")

        self.rate_eval_needs_rho = True
        self.rate_eval_needs_logrhoye = True
        self.rate_eval_needs_rhoye = True

        # we work from T not TFactors
        self.rate_eval_needs_tfactors = False
        self.rate_eval_needs_logtemp = True
        self.rate_eval_needs_temp = True

        self.rate_eval_needs_comp = True

        self.tabular = True

        # store the extrema of the thermodynamics
        _rhoy = self.tabular_data_table[::self.table_temp_lines, TableIndex.RHOY.value]
        _temp = self.tabular_data_table[0:self.table_temp_lines, TableIndex.T.value]

        self.table_Tmin = 10.0**(_temp.min())
        self.table_Tmax = 10.0**(_temp.max())
        self.table_rhoYmin = 10.0**(_rhoy.min())
        self.table_rhoYmax = 10.0**(_rhoy.max())

        self.interpolator = TableInterpolator(self.table_rhoy_lines, self.table_temp_lines,
                                              self.tabular_data_table)

    def __hash__(self):
        return hash((tuple(self.reactants), tuple(self.products)))

    def __eq__(self, other):
        """Determine whether two Rate objects are equal.  They are
        equal if they contain identical reactants and products.

        """

        if not isinstance(other, TabularWeakRate):
            return False

        return self.reactants == other.reactants and self.products == other.products

    def __add__(self, other):
        raise NotImplementedError("addition not defined for tabular rates")

    def _read_from_file(self, table_file):
        """Given a filename, read rate data from the file.

        Parameters
        ----------
        table_file : str, pathlib.Path
            The file object that contains the table data

        """

        self.table_file = table_file

        # set weak type
        if "electroncapture" in str(table_file):
            self.weak_type = "electron_capture"

        elif "betadecay" in str(table_file):
            # Assume beta-decay is beta_minus decay
            self.weak_type = "beta_neg"

        # read in the table data
        # there are a few header lines that start with "!", which we skip,
        # expect for the very first, which defines the nuclei in the form
        # reactant -> product

        t_data2d = []
        reactant = None
        product = None
        header_lines = 0
        with open(table_file) as tabular_file:
            for i, line in enumerate(tabular_file):
                if i == 0:
                    try:
                        # we have a line of the form:
                        # !65ni -> 65co, e- capture
                        # split it
                        g = re.match(r"!([\da-zA-Z]*) \-\> ([\da-zA-Z]*)[\w,\-]*", line)
                        reactant = g.group(1)
                        product = g.group(2)
                    except AttributeError:
                        # we have a line including spins, of the form:
                        # !17F (5/2+, 1/2+) -> 17O    e-capture   with screening effects
                        # this is mainly Suzuki rates.  The stuff in the (...) giving
                        # the spins can be complicated, but the key is that it is in
                        # parentheses.
                        g = re.match(r"!([\da-zA-Z]*)\s*\([\w\:\=\d/\+,\.\s\_\{\}]*\)\s+\-\> ([\da-zA-Z]*)[\w,\-]*", line)
                        reactant = g.group(1)
                        product = g.group(2)
                    header_lines += 1
                    continue
                if line.startswith("!"):
                    header_lines += 1
                    continue
                line = line.strip()
                # skip empty lines
                if not line:
                    continue
                # split the column values on whitespace
                t_data2d.append(line.split())

        try:
            self.reactants.append(Nucleus.from_cache(reactant.lower()))
            self.products.append(Nucleus.from_cache(product.lower()))
        except UnsupportedNucleus as ex:
            raise RateFileError(f'Nucleus objects could not be identified in {self.table_file}') from ex

        # convert the nested list of string values into a numpy float array
        self.tabular_data_table = np.array(t_data2d, dtype=np.float64)

        # get the number of rhoy lines
        self.table_header_lines = header_lines
        self.table_rhoy_lines = len(np.unique(self.tabular_data_table[:, 0]))
        self.table_temp_lines = len(np.unique(self.tabular_data_table[:, 1]))
        self.table_num_vars = 6  # Hard-coded number of variables in tables for now.
        self.table_index_name = f'j_{self.reactants[0]}_{self.products[0]}'

    def _set_screening(self):
        """Tabular rates are not currently screened (they are
        e-capture or beta-decay)

        """
        self.ion_screen = []
        self.screening_pairs = []

    def function_string_py(self):
        """Construct the python function that computes the rate.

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

        fstring += f"    {self.fname}_interpolator = TableInterpolator(*{self.fname}_info)\n"

        fstring += f"    r = {self.fname}_interpolator.interpolate(log_rhoY, log_T, TableIndex.RATE.value)\n"
        if not self.removed:
            fstring += f"    enu = {self.fname}_interpolator.interpolate(log_rhoY, log_T, TableIndex.NU.value)\n"
            fstring += f"    egamma = {self.fname}_interpolator.interpolate(log_rhoY, log_T, TableIndex.GAMMA.value)\n\n"
            fstring += f"    drate_drhoye = {self.fname}_interpolator.interpolate_dlogrhoy(log_rhoY, log_T, TableIndex.RATE.value)\n\n"

            fstring += f"    rate_eval.rates[RateIdx.{self.fname}] = 10.0**r\n"
            fstring += "    edot_nu = -10.0**enu\n"
            fstring += "    edot_gamma = 10.0**egamma\n"
            fstring += "    drate_drhoye = 10.0**r * drate_drhoye / (10.0**log_rhoY)\n"
            fstring += f"    rate_eval.enuc_weak += N_A * Y[j{self.reactants[0].raw}] * (edot_nu + edot_gamma)\n\n"
            fstring += f"    rate_eval.dweak_ydot_dYe[j{self.reactants[0].raw}] -= rho * Y[j{self.reactants[0].raw}] * drate_drhoye;\n"
            fstring += f"    rate_eval.dweak_ydot_dYe[j{self.products[0].raw}] += rho * Y[j{self.reactants[0].raw}] * drate_drhoye;\n\n"
        else:
            fstring += f"    rate_eval.rates[RateIdx.{self.fname}] = 10.0**r\n\n"

        return fstring

    def function_string_cxx(self, dtype="double", specifiers="inline",
                            leave_open=False, extra_args=None):
        """Return a string containing the C++ function that computes
        the rate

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

        if self.removed:
            fstring += "    amrex::ignore_unused(rho, Y);\n\n"

        fstring += "    weak_rate_t table_values{};\n"
        fstring += "    constexpr int do_T_derivatives = std::is_same_v<T, rate_derivs_t>;\n"
        fstring += f"    tabular_evaluate<do_T_derivatives>({self.table_index_name}_meta, {self.table_index_name}_rhoy, {self.table_index_name}_temp, {self.table_index_name}_data,\n"
        fstring += "                                        log_rhoy, rhoy, log_temp, temp, table_values);\n\n"

        fstring += f"    rate_eval.screened_rates(k_{self.fname}) = table_values.rate;\n"

        fstring += "    if constexpr (std::is_same_v<T, rate_derivs_t>) {\n"

        if not self.removed:
            fstring += f"        rate_eval.dscreened_rates_dT(k_{self.fname}) = table_values.drate_dT;\n\n"
            fstring += f"        // accumulate ∂/∂Y_e contributions to {self.reactants[0]!s} and {self.products[0]!s}\n"
            fstring += f"        // this is the derivative of ∂Y({self.reactants[0]!s})/∂t = -Y({self.reactants[0]!s}) λ and\n"
            fstring += f"        //                           ∂Y({self.products[0]!s})/∂t = +Y({self.reactants[0]!s}) λ\n"
            fstring += f"        rate_eval.dweak_ydot_dYe({self.reactants[0].cindex()}) -= rho * Y({self.reactants[0].cindex()}) * table_values.drate_drhoye;\n"
            fstring += f"        rate_eval.dweak_ydot_dYe({self.products[0].cindex()}) += rho * Y({self.reactants[0].cindex()}) * table_values.drate_drhoye;\n\n"
            fstring += "        // also accumulate the derivatives of ε_{ν,weak} with respect to T and Y\n"
            fstring += f"        rate_eval.denuc_weak_dY({self.reactants[0].cindex()}) += C::n_A * (table_values.enu + table_values.gamma);\n"
            fstring += f"        rate_eval.denuc_weak_dT += C::n_A * Y({self.reactants[0].cindex()}) * table_values.denu_dT;\n"
            fstring += "        // finally the derivatives of ε_{ν,weak} with respect to Ye\n"
            fstring += f"        rate_eval.denuc_weak_dYe += C::n_A * rho * Y({self.reactants[0].cindex()}) * table_values.denu_drhoye;\n"
        else:
            fstring += f"        rate_eval.dscreened_rates_dT(k_{self.fname}) = table_values.drate_dT;\n"

        fstring += "    }\n\n"

        if not self.removed:
            fstring += f"    rate_eval.enuc_weak += C::n_A * Y({self.reactants[0].cindex()}) * (table_values.enu + table_values.gamma);\n"

        if not leave_open:
            fstring += "}\n\n"

        return fstring

    def log_eval(self, T, *, rho=None, comp=None,
                 screen_func=None):
        """Evaluate the natural log of the reaction rate.

        Parameters
        ----------
        T : float
            the temperature to evaluate the rate at
        rho : float
            the density to evaluate the rate at.
        comp : float
            the composition (of type
            :py:class:`Composition <pynucastro.nucdata.composition.Composition>`)
            to evaluate the rate with.
        screen_func : Callable
            one of the screening functions from :py:mod:`pynucastro.screening`
            -- if provided, then the rate will include screening correction.
            Unused for Tabular weak rates since screening does not affect weak reactions.

        Returns
        -------
        float

        """

        if rho is None or comp is None:
            raise ValueError("rho (density) and comp (Composition) needs to be defined when evaluating Tabular Rate")

        rhoY = rho * comp.ye
        log10_r = self.interpolator.interpolate(np.log10(rhoY), np.log10(T),
                                                         TableIndex.RATE.value)
        return log10_r * np.log(10)

    @need_state
    def get_nu_loss(self, state):
        """Evaluate the neutrino loss for the rate.

        Parameters
        ----------
        state: ThermoState
            ThermoState containing relevant thermodynamic information used to
            evaluate neutrino loss. It knows about (rho, T, composition).

        Returns
        -------
        float

        """

        rhoY = state.rho * state.ye
        r = self.interpolator.interpolate(np.log10(rhoY), np.log10(state.T),
                                          TableIndex.NU.value)
        return 10**r

    @need_state
    def get_drate_drhoye(self, state):
        """Evaluate the ∂λ/∂(ρY_e) for the rate.

        Parameters
        ----------
        state: ThermoState
            ThermoState containing relevant thermodynamic information
            used to evaluate the rate derivative loss. It knows about
            (rho, T, composition).

        Returns
        -------
        float

        """

        rhoY = state.rho * state.ye
        log10_r = self.interpolator.interpolate(np.log10(rhoY), np.log10(state.T),
                                                         TableIndex.RATE.value)
        r = 10.0**log10_r

        dlogr_dlogrhoye = self.interpolator.interpolate_dlogrhoy(np.log10(rhoY), np.log10(state.T),
                                                                 TableIndex.RATE.value)

        dr_drhoye = r * dlogr_dlogrhoye / rhoY
        return dr_drhoye

    @need_state
    def eval_jacobian_term(self, state, y_i, *,
                           screen_func=None,
                           include_screening_comp_derivs=True):
        """Evaluate ∂flux/∂(y_i), the derivative of the rate with
        respect to ``y_i``.  This flux term has the full composition
        dependence, i.e., for a decay rate:

        flux = Y(p) λ(ρY_e, T)

        where p is the parent nucleus.  Note that there are 2 contributions,

        ∂flux/∂(y_i) = δ_{ip} λ + Y(p) ρ ∂λ/∂(ρY_e) Z_i

        where we used ∂Y_e/∂Y_i = Z_i

        Parameters
        ----------
        state: ThermoState
            ThermoState containing relevant thermodynamic information used to
            evaluate rates. It knows about (rho, T, composition).
        y_i : Nucleus
            the nucleus we are differentiating with respect to
        screen_func : Callable
            Screening doesn't apply for electron-capture / decay rates, but
            we include the argument here to ensure the interface is standard.
        include_screening_comp_derivs : bool
            do we include the derivatives of the screening factor with respect
            to composition (via the plasma state).

        Returns
        -------
        float

        """

        explicit_term = super().eval_jacobian_term(state, y_i,
                                                   screen_func=screen_func,
                                                   include_screening_comp_derivs=include_screening_comp_derivs)

        parent = self.reactants[0]
        Yp = state.comp[parent] / parent.A
        ye_term = state.rho * Yp * self.get_drate_drhoye(state)

        return explicit_term + ye_term * y_i.Z

    def plot(self, *, Tmin=None, Tmax=None, rhoYmin=None, rhoYmax=None,
             color_field='rate', figsize=(10, 10)):
        """Plot the rate or neutrino loss in the log10(ρ Y_e) and
        log10(T) plane.

        Parameters
        ----------
        Tmin : float
            minimum temperature for the plot
        Tmax : float
            maximum temperature for the plot
        rhoYmin : float
            minimum (ρ Y_e) for the plto
        rhoYmax : float
            maximum (ρ Y_e) for the plto
        color_field : str
            the field to plot.  Possible values are "rate" or "nu_loss"
        figsize : tuple
            the horizontal, vertical size (in inches) for the plot

        Returns
        -------
        matplotlib.figure.Figure

        """

        fig, ax = plt.subplots(figsize=figsize)

        if Tmin is None:
            Tmin = self.table_Tmin
        if Tmax is None:
            Tmax = self.table_Tmax
        if rhoYmin is None:
            rhoYmin = self.table_rhoYmin
        if rhoYmax is None:
            rhoYmax = self.table_rhoYmax

        data = self.tabular_data_table

        inde1 = data[:, TableIndex.T.value] <= np.log10(Tmax)
        inde2 = data[:, TableIndex.T.value] >= np.log10(Tmin)
        inde3 = data[:, TableIndex.RHOY.value] <= np.log10(rhoYmax)
        inde4 = data[:, TableIndex.RHOY.value] >= np.log10(rhoYmin)
        data_heatmap = data[inde1 & inde2 & inde3 & inde4].copy()

        rows, row_pos = np.unique(data_heatmap[:, 0], return_inverse=True)
        cols, col_pos = np.unique(data_heatmap[:, 1], return_inverse=True)
        pivot_table = np.zeros((len(rows), len(cols)), dtype=data_heatmap.dtype)

        if color_field == 'rate':
            icol = TableIndex.RATE.value
            title = f"{self.weak_type} rate in log10(1/s)"
            cmap = 'magma'

        elif color_field == 'nu_loss':
            icol = TableIndex.NU.value
            title = "neutrino energy loss rate in log10(erg/s)"
            cmap = 'viridis'

        else:
            raise ValueError("color_field must be either 'rate' or 'nu_loss'.")

        try:
            pivot_table[row_pos, col_pos] = data_heatmap[:, icol]
        except ValueError:
            print("Divide by zero encountered in log10\nChange the scale of T or rhoY")

        im = ax.imshow(pivot_table, cmap=cmap, origin="lower",
                       extent=[np.log10(Tmin), np.log10(Tmax), np.log10(rhoYmin), np.log10(rhoYmax)])
        fig.colorbar(im, ax=ax)

        ax.set_xlabel(r"$\log(T)$ [K]")
        ax.set_ylabel(r"$\log(\rho Y_e)$ [g/cm$^3$]")
        ax.set_title(fr"{self.pretty_string}" + "\n" + title)

        return fig


class TabularRate(TabularWeakRate):
    """A rate tabulated in terms of log10(ρ Y_e) and log10(T).

    .. deprecated:: 3.0
       ``TabularRate`` has been deprecated.  Use ``TabularWeakRate``
       instead.  ``TabularRate`` will be removed in version 3.1.

    Parameters
    ----------
    rfile : str, pathlib.Path, io.StringIO
        the file containing the data table

    """

    def __init__(self, *args, **kwargs):
        warnings.warn(
            "TabularRate is deprecated; use TabularWeakRate instead.",
            DeprecationWarning,
            stacklevel=2,
        )
        super().__init__(*args, **kwargs)

    # needed because __add__ is abstract in TabularWeakRate
    def __add__(self, other):
        raise NotImplementedError("addition not defined for tabular rates")
