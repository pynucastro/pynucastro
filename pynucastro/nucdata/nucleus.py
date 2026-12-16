"""Classes and methods to interface with files storing rate data."""

import matplotlib as mpl
import re
from pathlib import Path

from pynucastro.constants import constants
from pynucastro.nucdata.elements import PeriodicTable, UnidentifiedElement
from pynucastro.nucdata.halflife_table import HalfLifeTable
from pynucastro.nucdata.mass_table import MassTable
from pynucastro.nucdata.partition_function import PartitionFunctionCollection
from pynucastro.nucdata.spin_table import SpinTable

_pynucastro_dir = Path(__file__).parents[1]
_pynucastro_rates_dir = _pynucastro_dir/'library'
_pynucastro_tabular_dir = _pynucastro_rates_dir/'tabular'

# read the various tables with nuclear properties at the module-level
_mass_table = MassTable()
_halflife_table = HalfLifeTable()
_spin_table = SpinTable()

# read the partition function table once and store it at the module-level
_pcollection = PartitionFunctionCollection(use_high_temperatures=True, use_set='frdm')

_NUCLEUS_SYMBOL_MASS_RE = re.compile(r"^([a-zA-Z]+)(\d*)$")
_NUCLEUS_MASS_SYMBOL_RE = re.compile(r"^(\d*)([a-zA-Z]*)$")

# this matches something like "ni56-58,60"
_NUCLEUS_RANGE_RE = re.compile(r"([A-Za-z]+)(\d+(?:-\d+)?(?:,\d+(?:-\d+)?)*)")

# Note: for Nubase 2020, we need to use the CODATA 18 constants
_mass_H = _mass_table.get_mass_diff(a=1, z=1) + constants.m_u_MeV_C18


class UnsupportedNucleus(Exception):
    """Exception for a nucleus that we do not know about."""


class Nucleus:
    """A nucleus that participates in a reaction.

    Parameters
    ----------
    name : str
        name of the nucleus (e.g. "c12" or "12C").  This is
        case-insensitive.
    dummy : bool
        a dummy nucleus is one that we can use where
        a nucleus is needed, but it is not considered
        to be part of the network

    Attributes
    ----------
    Z : float
        atomic number
    N : float
        neutron number
    A : float
        atomic mass
    short_spec_name : str
        nucleus abbreviation (e.g. "he4")
    caps_name : str
        capitalized short species name (e.g. "He4")
    el : str
        element name (e.g. "he")
    pretty : str
        LaTeX formatted version of the nucleus name
    dm : float
        mass excess (MeV)
    nucbind : float
        nuclear binding energy (MeV / nucleon)
    A_nuc : float
        nuclear mass (amu)
    mass : float
        nuclear mass (MeV)
    tau : float
        half life (s)
    spin_states : int
        the ground state spin
    partition_function : PartitionFunction
        the `PartitionFunction` object for this nucleus, which
        allows for the evaluation of the temperature-dependent
        partition function.
    dummy : bool
        is this a dummy nucleus
    nse : bool
        an NSE proton has the same properties
        as a proton but compares as being distinct
    spin_reliable : bool
        whether the number of spin states is supported by
        experimentally strong arguments
    """

    _cache = {}

    def __init__(self, name, dummy=False):
        name = name.lower()
        self.raw = name

        self.dummy = dummy
        self.nse = False

        # element symbol and atomic weight
        if name == "p":
            self.el = "h"
            self.A = 1
            self.short_spec_name = "h1"
            self.caps_name = "p"
        elif name == "d":
            self.el = "h"
            self.A = 2
            self.short_spec_name = "h2"
            self.caps_name = "H2"
        elif name == "t":
            self.el = "h"
            self.A = 3
            self.short_spec_name = "h3"
            self.caps_name = "H3"
        elif name == "a":
            #this is a convenience, enabling the use of a commonly-used alias:
            #    He4 --> \alpha --> "a" , e.g. c12(a,g)o16
            self.el = "he"
            self.A = 4
            self.short_spec_name = "he4"
            self.raw = "he4"
            self.caps_name = "He4"
        elif name in ("n", 'neut'):
            self.el = "n"
            self.A = 1
            self.Z = 0
            self.N = 1
            self.short_spec_name = "n"
            self.spec_name = "neutron"
            self.pretty = fr"\mathrm{{{self.el}}}"
            self.caps_name = "n"
        elif name == "p_nse":
            # this is a proton with a different name
            # it is meant to be used in iron-group rates
            # in NSE
            self.el = "h"
            self.A = 1
            self.Z = 1
            self.N = 0
            self.short_spec_name = "p_nse"
            self.spec_name = "proton-nse"
            self.pretty = r"\mathrm{p}_\mathrm{NSE}"
            self.caps_name = "p_NSE"
            self.nse = True
        elif name.lower().strip() in ("al-6", "al*6"):
            raise UnsupportedNucleus("isomers of Al26 are not currently supported")
        else:
            if e := _NUCLEUS_SYMBOL_MASS_RE.match(name):
                self.el = e.group(1).title()  # chemical symbol
                self.A = int(e.group(2))
            elif e := _NUCLEUS_MASS_SYMBOL_RE.match(name):
                self.el = e.group(2).title()  # chemical symbol
                self.A = int(e.group(1))
            if e is None:
                raise ValueError(f"invalid nucleus string, {name}")

            assert self.el
            assert self.A >= 0
            self.short_spec_name = f"{self.el.lower()}{self.A}"
            self.raw = f"{self.el.lower()}{self.A}"
            self.caps_name = self.short_spec_name.capitalize()

        # use lowercase element abbreviation regardless the case of the input
        self.el = self.el.lower()

        # atomic number comes from periodic table
        if name not in ["n", "neut", "p_nse"]:
            i = PeriodicTable.lookup_abbreviation(self.el)
            self.Z = i.Z
            assert isinstance(self.Z, int)
            assert self.Z >= 0
            self.N = self.A - self.Z
            assert isinstance(self.N, int)
            assert self.N >= 0

            # long name
            self.spec_name = f'{i.name}-{self.A}'

            # latex formatted style
            self.pretty = fr"{{}}^{{{self.A}}}\mathrm{{{self.el.capitalize()}}}"

        # set the number of spin states
        try:
            self.spin_states = _spin_table.get_spin_states(a=self.A, z=self.Z)
            self.spin_reliable = _spin_table.get_spin_reliability(a=self.A, z=self.Z)
        except NotImplementedError:
            self.spin_states = None
            self.spin_reliable = False

        # set a partition function object to every nucleus
        try:
            self.partition_function = _pcollection.get_partition_function(self.short_spec_name)
        except ValueError:
            self.partition_function = None

        # nuclear mass
        try:
            self.dm = _mass_table.get_mass_diff(a=self.A, z=self.Z)
            self.A_nuc = float(self.A) + self.dm / constants.m_u_MeV_C18
            self.mass = self.A * constants.m_u_MeV_C18 + self.dm
            B = (self.Z * _mass_H + self.N * constants.m_n_MeV_C18) - self.mass
            self.nucbind = B / self.A

        except NotImplementedError:
            self.dm = None
            self.A_nuc = None
            self.mass = None
            self.nucbind = None

        # halflife
        try:
            self.tau = _halflife_table.get_halflife(a=self.A, z=self.Z)
        except NotImplementedError:
            self.tau = None

    @classmethod
    def from_cache(cls, name, dummy=False):
        """Check if we've already created this nucleus, and if so,
        return a reference to it from the cache.

        Parameters
        ----------
        name : str
            name of the nucleus (e.g. "c12")
        dummy : bool
            a dummy nucleus is one that we can use where
            a nucleus is needed, but it is not considered
            to be part of the network

        Returns
        -------
        Nucleus
        """

        key = (name.lower(), dummy)
        if key not in cls._cache:
            cls._cache[key] = cls(name, dummy)
        return cls._cache[key]

    @classmethod
    def from_Z_A(cls, Z, A, dummy=False):
        """Create a nucleus given Z and A

        Parameters
        ----------
        Z : int
            atomic number
        A : int
            atomic weight
        dummy : bool
            a dummy nucleus is one that we can use where
            a nucleus is needed, but it is not considered
            to be part of the network

        Returns
        -------
        Nucleus
        """

        # checks if Z and A are valid inputs
        if not (isinstance(Z, int) and isinstance(A, int)):
            raise TypeError("Nucleus Z and A must be integers")
        if not (Z >= 0 and A >= 0):
            raise ValueError("Nucleus Z and A must be non-negative")
        if Z > A:
            raise ValueError("Nucleus Z can't be bigger than A")

        # checks if neutron
        if (Z, A) == (0, 1):
            return cls.from_cache("n", dummy)

        # otherwise, finds element Z on the periodic table
        i = PeriodicTable.lookup_Z(Z)
        if i is None:
            raise UnidentifiedElement(f"Element {Z} could not be found")

        name = i.abbreviation + str(A)
        return cls.from_cache(name, dummy)

    def summary(self):
        """Print a summary of the nuclear properties"""

        heading = f"{self.caps_name} / {self.spec_name}"
        print(heading)
        print("-"*len(heading))
        print(f"  A: {self.A}")
        print(f"  N: {self.N}")
        print(f"  Z: {self.Z}")

        print("")
        print(f"  mass: {self.mass:.5f} MeV")
        print(f"  mass excess: {self.dm:.5f} MeV")
        print(f"  binding energy / nucleon: {self.nucbind:.5f} MeV")

        print("")
        if self.tau == "stable":
            print(f"  half-life: {self.tau}")
        else:
            print(f"  half-life: {self.tau} s")

        print("")
        if self.partition_function:
            print("  partition function: available")
        else:
            print("  partition function: not available")

        if self.spin_states:
            print(f"  spin states: {self.spin_states}")
        else:
            print("  spin states: not available")

        print("")
        print(f"  dummy: {self.dummy}")
        print(f"  nse: {self.nse}")
        print(f"  spin states are reliable: {self.spin_reliable}")

    def __repr__(self):
        if self.raw not in ("p", "p_nse", "d", "t", "n"):
            return self.raw.capitalize()
        return self.raw

    def __hash__(self):
        # Nuclei also compare equal to (Z, A) tuples.  Including el or nse
        # here would violate the equal-objects-have-equal-hashes contract.
        return hash((self.Z, self.A))

    def c(self):
        """Return the capitalized-style name"""
        return self.caps_name

    def cindex(self):
        """Return the name for C++ indexing"""
        return self.short_spec_name.capitalize()

    def __eq__(self, other):
        if isinstance(other, Nucleus):
            return (self.el == other.el and
                    self.Z == other.Z and self.A == other.A and
                    self.nse == other.nse)
        if isinstance(other, tuple):
            return (self.Z, self.A) == other
        return NotImplemented

    def __lt__(self, other):
        if not self.Z == other.Z:
            return self.Z < other.Z
        return self.A < other.A

    def __add__(self, other):
        Z = self.Z + other.Z
        A = self.A + other.A
        dummy = self.dummy and other.dummy
        return Nucleus.from_Z_A(Z, A, dummy)

    def __sub__(self, other):
        Z = self.Z - other.Z
        A = self.A - other.A
        dummy = self.dummy and other.dummy
        return Nucleus.from_Z_A(Z, A, dummy)

    def get_part_func_threshold_temp(self):
        """Return the temperature [GK] corresponding to the last value where
        the log(partition function) is equal to 0.  For temperatures higher
        than this, the log(partition function) is not equal to 0.

        Returns
        -------
        float

        """

        threshold_T9 = -1.0
        for T9, log_pf in zip(self.partition_function.T9_points,
                              self.partition_function.log_pf_data):

            if log_pf == 0.0:
                threshold_T9 = T9
            else:
                break

        return threshold_T9

    @classmethod
    def cast(cls, obj):
        """Create a Nucleus from a string

        Parameters
        ----------
        obj : str or Nucleus
            the object to cast.  If it is a `Nucleus`, then we simply return
            it.

        Returns
        -------
        Nucleus
        """
        if isinstance(obj, cls):
            return obj
        if isinstance(obj, str):
            return cls.from_cache(obj)
        raise TypeError("Invalid type passed to Nucleus.cast() (expected str or Nucleus)")

    @classmethod
    def cast_list(cls, lst, *, allow_None=False, allow_single=False):
        """Convert a list of objects into a list of Nucleus objects

        Parameters
        ----------
        lst : list
            a list of `str` or `Nucleus`
        allow_None : bool
            allow lst = None and simply return None
        allow_single : bool
            allow lst to be a single `str` or `Nucleus` instead
            of a `list`

        Returns
        -------
        list
        """

        if allow_None and lst is None:
            return lst
        if isinstance(lst, (str, cls)):
            if allow_single:
                return [cls.cast(lst)]
            raise ValueError("Single object passed to Nucleus.cast_list() instead of list")
        return [cls.cast(obj) for obj in lst]


def parse_nuclei_group(nstr):
    """Parse a string representing a group of nuclei, like "ni56-58,60"
    and return a list of Nucleus objects

    Parameters
    ----------
    nstr : str
        A string representing a group of nuclei consisting of a single
        element name followed by mass numbers, using "-" for a range and
        "," for single values in the sequence.

    Returns
    -------
    list(Nucleus)

    """

    match = _NUCLEUS_RANGE_RE.fullmatch(nstr)

    if not match:
        raise ValueError(f"invalid nuclei range specification: {nstr!r}")
    element, numbers = match.groups()
    result = []

    for part in numbers.split(","):
        if "-" in part:
            start, end = map(int, part.split("-"))
            result.extend(Nucleus(f"{element}{n}") for n in range(start, end+1))
        else:
            result.append(Nucleus(f"{element}{int(part)}"))

    return result


def get_nuclei_in_range(name=None, *,
                        Z_range=None, A_range=None, neutron_excess_range=None):
    """Create a range of nuclei.  Both the proton number(s) and mass
    range need to be specified.  This can be done in several ways:

    * proton number: give either a single element name via `name`
      (e.g., "Fe") or the range of proton numbers via ``Z_range``

    * masses: give either the range of atomic weights via ``A_range`` or
      the range of neutron excess, ``neutron_excess_range``.

    Parameters
    ----------
    name : str
        the element name for a single atomic number
    Z_range : Iterable(int)
        minimum and maximum atomic number
    A_range : Iterable(int)
        minimum and maximum atomic weight
    neutron_excess_range : Iterable(int)
        the minimum and maximum value of N-Z

    Returns
    -------
    list(Nucleus)

    Examples
    --------
    Get all of the oxygen isotopes that have anywhere from 2 fewer
    neutrons than protons to 2 more neutrons than protons:

    >>> nuc = get_nuclei_in_range("O", neutron_excess_range=[-2, 2])

    Get all the iron, cobalt, and nickel nuclei with masses in the
    range 52 to 64

    >>> nuc = get_nuclei_in_range(Z_range=[26, 28], A_range=[52, 64])

    """

    if name is None and Z_range is None:
        raise ValueError("one of name or Z_range need to be provided")

    elements = []
    if name:
        elements.append(name)
    else:
        for z in range(Z_range[0], Z_range[1]+1):
            elements.append(PeriodicTable.lookup_Z(z).abbreviation)

    if A_range is None and neutron_excess_range is None:
        raise ValueError("one of A_range or neutron_excess_range need to be provided")

    nuc_list = []

    for e in elements:
        if A_range:
            for a in range(A_range[0], A_range[1]+1):
                nuc = f"{e}{a}"
                nuc_list.append(Nucleus(nuc))
        else:
            # find the Z for this element
            Z = PeriodicTable.lookup_abbreviation(e.lower()).Z
            A_symmetric = 2 * Z
            for a in range(A_symmetric + neutron_excess_range[0],
                           A_symmetric + neutron_excess_range[1] + 1):
                nuc = f"{e}{a}"
                nuc_list.append(Nucleus(nuc))

    return nuc_list


def get_all_nuclei():
    """Return a list with every Nucleus that has a known mass.

    Returns
    -------
    list

    """

    nuc_list = []

    for (A, Z) in _mass_table.mass_diff:
        if Z == 0 and A == 1:
            nuc = "n"
        else:
            el = PeriodicTable.lookup_Z(Z)
            nuc = f"{el.abbreviation}{A}"
        nuc_list.append(Nucleus(nuc))

    return nuc_list


def _add_squares(ax, nuclei, width, color='black', hatch=None, background_color='white'):
    if not isinstance(background_color, list):
        background_color = [background_color]*len(nuclei)
    patchlist = []
    for n, b in zip(nuclei, background_color):
        if hatch is not None:
            patchlist.append(mpl.patches.Rectangle((n.Z-width/2, n.N-width/2), width, width, fill=True, facecolor=b, edgecolor=color))
        else:
            patchlist.append(mpl.patches.Rectangle((n.Z-width/2, n.N-width/2), width, width, fill=True, color=color))
    ax.add_collection(mpl.collections.PatchCollection(patchlist, match_original=True, hatch=hatch))


def nuclei_plot_segre(nuclei, approx_nuclei=None, inert_nuclei=None, zoom=True, title=None, outfile=None):
    """Make a plot of the listed nuclei against a background of all
    known stable and unstable isotopes. This format was first published
    by Emilio Segrè in 1945.

    Parameters
    ----------
    nuclei : list(Nucleus)
        the isotopes to highlight on the chart. Passing an empty list
        shows the full Segrè chart
    approx_nuclei : list(Nucleus)
        isotopes to color with an X hatching
    inert_nuclei : list(Nucleus)
        isotopes to color with a dotted hatching
    zoom : bool
        whether to center the chart on the highlighted elements only
    title : str
        adds a title to the chart
    outfile : str
        outputs the chart to this file name

    Returns
    -------
    matplotlib.figure.Figure

    """

    width = 0.84
    color_unstab = "#ffc59e"
    color_stable = "#bdb9b9"
    color_select = "#991e1e"

    isotopes_all = [Nucleus.from_Z_A(Z, A) for A, Z in _mass_table.mass_diff]
    isotopes_stable = [Nucleus.from_Z_A(Z, A) for (A, Z), tau in _halflife_table.halflife.items() if tau == 'stable']

    max_Z = max([nuc.Z for nuc in isotopes_all])
    max_N = max([nuc.N for nuc in isotopes_all])
    if zoom and len(nuclei) > 0:
        max_Z = max([nuc.Z for nuc in nuclei])
        max_N = max([nuc.N for nuc in nuclei])

    fig, ax = mpl.pyplot.subplots(figsize=(10, 12))

    _add_squares(ax, isotopes_all, width, color=color_unstab)
    _add_squares(ax, isotopes_stable, width, color=color_stable)
    _add_squares(ax, nuclei, width, color=color_select)
    if approx_nuclei is not None:
        background_color = [color_stable if n in isotopes_stable else color_unstab for n in approx_nuclei]
        _add_squares(ax, approx_nuclei, width, color=color_select, hatch='xx', background_color=background_color)
    if inert_nuclei is not None:
        background_color = [color_stable if n in isotopes_stable else color_unstab for n in inert_nuclei]
        _add_squares(ax, inert_nuclei, width, color=color_select, hatch='..', background_color=background_color)

    ax.set_aspect('equal')
    ax.set_xlim(-2, max_Z + 4)
    ax.set_ylim(-2, max_N + 4)
    ax.set_xlabel('Z (protons)')
    ax.set_ylabel('N (neutrons)')
    
    if title is not None:
        fig.suptitle(title)

    mpl.pyplot.tight_layout()

    legend_marker_size = 12
    handles = ([
        mpl.lines.Line2D([0], [0], markerfacecolor=color_select, label='Nuclei in selection',
                      marker='s', markersize=legend_marker_size, ls='', markeredgewidth=0)
    ] if len(nuclei) > 0 else []) + ([
        mpl.lines.Line2D([0], [0], markerfacecolor='white', label='Approximated-out nuclei',
                      markeredgecolor=color_select, hatch='xx',
                      marker='s', markersize=legend_marker_size, ls='', markeredgewidth=0)
    ] if approx_nuclei is not None else []) + ([
        mpl.lines.Line2D([0], [0], markerfacecolor='white', label='Inert nuclei',
                      markeredgecolor=color_select, hatch='..',
                      marker='s', markersize=legend_marker_size, ls='', markeredgewidth=0)
    ] if inert_nuclei is not None else []) + [
        mpl.lines.Line2D([0], [0], markerfacecolor=color_stable, label='Stable',
                      marker='s', markersize=legend_marker_size, ls='', markeredgewidth=0),
        mpl.lines.Line2D([0], [0], markerfacecolor=color_unstab, label='Unstable',
                      marker='s', markersize=legend_marker_size, ls='', markeredgewidth=0),
    ]
    ax.legend(handles=handles, loc='lower right', frameon=False)

    if outfile is not None:
        fig.savefig(outfile)

    return fig
