"""Classes for managing and filtering nuclear reaction rate data from
multiple sources.

"""

import bz2
import collections
import copy
import inspect
import io
import re
from itertools import islice
from os import walk
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from pynucastro.nucdata import Nucleus, UnsupportedNucleus
from pynucastro.rates import alternate_rates
from pynucastro.rates.derived_rate import DerivedRate
from pynucastro.rates.files import _find_rate_file, get_rates_dir
from pynucastro.rates.known_duplicates import (find_duplicate_rates,
                                               is_allowed_dupe)
from pynucastro.rates.rate import Rate
from pynucastro.rates.reaclib_rate import ReacLibRate
from pynucastro.rates.starlib_rate import StarLibRate
from pynucastro.rates.tabular_rate import TabularWeakRate


def _rate_name_to_nuc(name):

    # first try to interpret name as A(x,y)B
    rate_str = re.compile(r"([A-Za-z0-9]+)\(([A-Za-z0-9_]*),([A-Za-z0-9_]*)\)([A-Za-z0-9]+)",
                          re.IGNORECASE)
    nucs = rate_str.search(name)
    try:
        _r = [nucs.group(1), nucs.group(2)]
        _p = [nucs.group(3), nucs.group(4)]
    except AttributeError:
        return None

    # now try to make nuclei objects.
    reactants = []
    for nuc in _r:
        if nuc == "":
            continue
        try:
            n = Nucleus(nuc)
            reactants.append(n)
        except (ValueError, AssertionError):
            # we need to interpret some things specially
            if nuc.lower() in ["e", "nu", "_", "g", "gamma"]:
                # electrons, neutrinos, gammas, and nothing
                continue

            # Consider combinations of single letter light isotope
            for l in nuc.lower():
                try:
                    reactants.append(Nucleus(l))
                except (ValueError, AssertionError) as exc:
                    raise ValueError(f"Couldn't deal with {nuc}") from exc

    products = []
    for nuc in _p:
        if nuc == "":
            continue
        try:
            n = Nucleus(nuc)
            products.append(n)
        except (ValueError, AssertionError):
            # we need to interpret some things specially
            if nuc.lower() in ["e", "nu", "_", "g", "gamma"]:
                # first electrons and neutrinos, gammas, and nothing
                continue

            # Consider combinations of single letter light isotope
            for l in nuc.lower():
                try:
                    products.append(Nucleus(l))
                except (ValueError, AssertionError) as exc:
                    raise ValueError(f"Couldn't deal with {nuc}") from exc

    return reactants, products


def capitalize_id(rate_id, delimiter):
    """Capitalize a ``Rate`` ``rid`` or ``fname`` given the delimiter.
    The delimiter is usually either "_" or " "

    Parameters
    ----------
    rate_id : str
        the rate's id or rate's fname
    delimiter : str
        the delimiter used to split the rid into substrings

    Returns
    -------
    str

    """

    # assume that Nucleus name will be letter+numbers, i.e. He4
    # This ignores neutron and proton, n and p, as intended.
    NUC_RE = re.compile(r"^([a-zA-Z]+)(\d+)$")

    id_parts = rate_id.split(delimiter)
    id_mod = []

    for part in id_parts:
        m = NUC_RE.match(part)
        if m:
            nuc, A = m.groups()
            id_mod.append(nuc.capitalize() + A)
        else:
            id_mod.append(part)

    id_mod = delimiter.join(id_mod)
    return id_mod


class Library:
    """A Library is a container storing multiple rates that allows for
    filtering rates based on rules, managing duplicate rates, and
    selecting subsets of rates based on properties.  At its heart is a
    ``dict`` of rates keyed by the rate id.

    A library may contain rates from a single source, or be created by
    adding or subtracting existing Library objects.

    Parameters
    ----------
    rates : list, dict, Rate
        a single :py:class:`Rate <pynucastro.rates.rate.Rate>` or an
        iterable of `Rate` objects.  If it is a dictionary, then it
        should be keyed by the rate id.

    """

    def __init__(self, rates=None):
        self._rates = {}

        if rates:
            if isinstance(rates, Rate):
                rates = [rates]
            if isinstance(rates, dict):
                self._rates = rates
            elif isinstance(rates, (list, set)):
                self.add_rates(rates)
            else:
                raise TypeError("rates in Library constructor must be a Rate object, list of Rate objects, or dictionary of Rate objects keyed by Rate.id")

    def get_rates(self, *, as_copies=False):
        """Return a list of the rates in this library.

        Parameters
        ----------
        as_copies : bool
            Do we return a copy of the rate?  This is useful since it
            will no longer be a reference to a rate in the underlying
            library.

        Returns
        -------
        list

        """

        if as_copies:
            rates = []
            for r in self._rates.values():
                rates.append(copy.copy(r))
            return rates

        return list(self._rates.values())

    def get_rate(self, rate_id):
        """Return a rate matching the id or fname provided.

        Parameters
        ----------
        rate_id : str
            rid of the Rate or the fname, as returned by Rate.fname.
            The base name of the fname, i.e. without label, is also accepted.

        Returns
        -------
        Rate

        """

        # rid case
        try:
            rid_mod = capitalize_id(rate_id, " ")
            return self._rates[rid_mod]
        except KeyError:
            pass

        # fname case
        fname_mod = capitalize_id(rate_id, "_")
        matched_rates = []
        for q in self.get_rates():
            # Get the base fname. Assume that fname follows reactants_to_products_label
            q_base_fname = q.fname.split(f'_{q.label}')[0]
            if fname_mod in (q.fname, q_base_fname):
                matched_rates.append(q)

        if not matched_rates:
            raise LookupError(f"rate identifier {rate_id!r} does not match a rate in this library.")

        if len(matched_rates) > 1:
            raise LookupError(f"rate identifier {rate_id!r} is ambiguous. It matched {[q.fname for q in matched_rates]}.")

        return matched_rates[0]

    @property
    def num_rates(self):
        """Get the total number of rates in the Library

        Returns
        -------
        int

        """
        return len(self.get_rates())

    def add_rate(self, rate):
        """Manually add a rate to the library.

        Parameters
        ----------
        rate : Rate
            The rate to add

        """

        if not isinstance(rate, Rate):
            raise TypeError(f"invalid Rate object {rate}")
        rid = rate.id

        if rid in self._rates:
            raise ValueError(f"supplied a Rate object already in the Library: {rid}")
        self._rates[rid] = rate

    def add_rates(self, ratelist):
        """Add multiple rates to the library

        Parameters
        ----------
        ratelist : list of Rate
            the list of rates to add to the library.

        """

        for rate in ratelist:
            self.add_rate(rate)

    def get_rate_by_name(self, name):
        """Given a string representing a rate in the form 'A(x,y)B'
        (or a list of strings for multiple rates) return the Rate
        objects that match from the Library.  If there are multiple
        inputs, then a list of Rate objects is returned.

        Parameters
        ----------
        name : str, Iterable(str)
            the name of the rate, in the form "A(x,y)B"

        Returns
        -------
        rates : list(Rate), Rate
            A single rate or a list of rates

        """

        rate_name_list = name
        if isinstance(name, str):
            rate_name_list = [name]

        rates_out = []

        for rname in rate_name_list:
            reactants, products = _rate_name_to_nuc(rname)

            rf = RateFilter(reactants=reactants, products=products)
            _lib = self.filter(rf)
            if _lib is None:
                print(f"rate {rname} not found")
                continue
            rates_out += _lib.get_rates()

        if len(rates_out) == 0:
            return None
        if len(rates_out) == 1:
            return rates_out[0]
        return rates_out

    def remove_rate(self, rate):
        """Manually remove a rate from the library by supplying the
        short name "A(x,y)B", a ``Rate`` object, or the rate id
        (``Rate.id``)

        Parameters
        ----------
        rate : str, Rate
            The rate to remove from the library.

        """

        if isinstance(rate, Rate):
            rid = rate.id
            self._rates.pop(rid)
        elif isinstance(rate, str):
            if rate in self._rates:
                # we matched on rate.id
                self._rates.pop(rate)
                return
            if _rate_name_to_nuc(rate) is None:
                raise LookupError(f"unknown rate identifier: {rate!r}")
            found_rate = self.get_rate_by_name(rate)
            if found_rate is None:
                raise LookupError(f"rate not found: {rate!r}")
            if isinstance(found_rate, list):
                raise LookupError(f"ambiguous rate name: {rate!r}")
            self._rates.pop(found_rate.id)

    def get_nuclei(self):
        """Get the list of unique nuclei in the library

        Returns
        -------
        set

        """

        return {nuc for r in self.get_rates() for nuc in r.reactants + r.products}

    def heaviest(self):
        """Return the heaviest nuclide in this library.
        This will have the highest A.  In event that multiple nuclei have
        the same A, then the most neutron-rich nucleus with atomic weight
        A is returned.

        Returns
        -------
        Nucleus

        """

        nuc = None
        for r in self.get_rates():
            rnuc = r.heaviest()
            if nuc:
                if rnuc.A > nuc.A or (rnuc.A == nuc.A and rnuc.Z < nuc.Z):
                    nuc = rnuc
            else:
                nuc = rnuc
        return nuc

    def lightest(self):
        """Return the lightest nuclide in this library.
        This will have the lowest A.  If two nuclei have the same A, then
        the one with the highest Z is returned.

        Returns
        -------
        Nucleus

        """

        nuc = None
        for r in self.get_rates():
            rnuc = r.lightest()
            if nuc:
                if rnuc.A < nuc.A or (rnuc.A == nuc.A and rnuc.Z > nuc.Z):
                    nuc = rnuc
            else:
                nuc = rnuc
        return nuc

    def __repr__(self):
        """Return a string containing the rates IDs in this library."""
        rstrings = []
        tmp_rates = [v for k, v in self._rates.items()]
        for r in sorted(tmp_rates):
            if r.Q is not None and r.Q >= 0:
                rstrings.append(f'{r.__repr__():30} [Q = {float(r.Q):6.2f} MeV] ({r.id})')
        for r in sorted(tmp_rates):
            if r.Q is not None and r.Q < 0:
                rstrings.append(f'{r.__repr__():30} [Q = {float(r.Q):6.2f} MeV] ({r.id})')

        for r in sorted(tmp_rates):
            if r.Q is None:
                rstrings.append(f'{r.__repr__():30} ({r.id})')

        return '\n'.join(rstrings)

    def __add__(self, other):
        """Add two libraries to get a library containing rates from
        both.  Note: if a rate in the other library shares the same
        id as a rate in this library, then it is not added.

        Returns
        -------
        Library

        """
        new_rates = self._rates.copy()
        for rid, r in other._rates.items():
            if rid in new_rates:
                if r != new_rates[rid]:
                    raise ValueError(f'rate {r} defined differently in libraries')
            else:
                new_rates[rid] = r
        new_library = Library(rates=new_rates)
        return new_library

    def __sub__(self, other):
        """Return a Library containing the rates in this library that
        are not contained in other_library

        """

        remaining = {rid: rate for rid, rate in self._rates.items()
                     if rid not in other._rates}
        return Library(rates=remaining)

    def __contains__(self, rate):
        """Return true if rate is in our library"""

        # we store rates as a dict keyed by rate.id
        return rate.id in self._rates

    def get_rate_by_nuclei(self, reactants, products):
        """Given a list of reactants and products, return any matching
        rates

        Parameters
        ----------
        reactants : list of Nucleus or str
            the list of nuclei that serve as reactants.
        products : list of Nucleus or str
            the list of nuclei that serve as products.

        Returns
        -------
        Rate, list(Rate)
            a list of Rate object or a single Rate (if there is only one)

        """

        reactants = sorted(Nucleus.cast_list(reactants))
        products = sorted(Nucleus.cast_list(products))
        _tmp = [r for r in self.get_rates() if
                sorted(r.reactants) == reactants and
                sorted(r.products) == products]

        if not _tmp:
            return None
        if len(_tmp) == 1:
            return _tmp[0]
        return _tmp

    def find_duplicate_links(self):
        """Find instances of multiple rates having the same reactants
        and products.  These may not be the same Rate object (e.g.,
        one could be tabular the other a simple decay), but they will
        present themselves in the network as the same link.

        Returns
        -------
        duplicate_rates : list
            a list where each entry is a list of all the rates
            that share the same link.

        """

        duplicates = find_duplicate_rates(self.get_rates())

        # there are some allowed duplicates for special cases.  We
        # will now check for those
        dupe_to_remove = []
        for dupe in duplicates:
            if is_allowed_dupe(dupe):
                dupe_to_remove.append(dupe)

        for dupe in dupe_to_remove:
            duplicates.remove(dupe)

        return duplicates

    def eliminate_duplicates(self, *, rate_type_preference='tabular'):
        """Attempt to eliminate duplicate rates for the same link.
        Presently, this works for the case where there are 2 or 3 instances
        of the same link. The duplicate rates must be instances of
        ``ReacLibRate`` (or derived from it), ``TabularWeakRate``, and/or
        ``StarLibRate``

        Parameters
        ----------
        rate_type_preference : list[str] or str
            In what priority should different rate types be
            eliminated for a given group of duplicate rates.
            Default priority is "tabular" -> "starlib" -> "reaclib".
            Passing "tabular" sets default priority
            Passing "reaclib" sets "reaclib" -> "tabular" -> "starlib"
            Passing "starlib" sets "starlib" -> "tabular" -> "reaclib"
            One may also pass a list[str] with custom priority
        """

        duplicates = self.find_duplicate_links()

        if rate_type_preference == "tabular":
            rate_type_preference = ["tabular", "starlib", "reaclib"]
        elif rate_type_preference == "reaclib":
            rate_type_preference = ["reaclib", "tabular", "starlib"]
        elif rate_type_preference == "starlib":
            rate_type_preference = ["starlib", "tabular", "reaclib"]

        # this dict sets up the rate types given a preferred rate
        types = {"tabular": lambda r: isinstance(r, TabularWeakRate),
                 "starlib": lambda r: isinstance(r, StarLibRate),
                 "reaclib": lambda r: isinstance(r, ReacLibRate)}

        rates_to_remove = []
        for group in duplicates:
            for pref_type in rate_type_preference:
                match = [r for r in group if types[pref_type](r)]

                if len(match) == 2 and all((isinstance(r, ReacLibRate) for r in match)):
                    rate_a, rate_b = match

                    if all((len(r.sets) == 1 for r in match)):
                        info_a = rate_a.sets[0]
                        info_b = rate_b.sets[0]

                        # if two rates are both included in the recommended rates by ReacLib,
                        # I found that:
                        # (1) one was constant with respect to temperature, and originated
                        # from wc17
                        # (2) and the other was derived from the inverse (marked by the 'v'
                        # flag), originated from rath or ths8, and had a comment "unrecommended
                        # via script" when viewed online at the ReacLib website.
                        #
                        # Knowing that (1) looks constant, I choose to keep (2). We identify
                        # (2) by .derived_from_inverse.

                        if info_a.derived_from_inverse and not info_b.derived_from_inverse:
                            match = [rate_a]
                        elif info_b.derived_from_inverse and not info_a.derived_from_inverse:
                            match = [rate_b]

                if match:
                    rates_to_remove.extend([r for r in group if r not in match])
                    break

        for r in rates_to_remove:
            self.remove_rate(r)

    def linking_nuclei(self, nuclist, *, with_reverse=True,
                       print_warning=True):
        """Return a library containing the rates linking the list of
        nuclei passed in.

        Parameters
        ----------
        nuclist : list of str or Nucleus
            the nuclei to link (either the string names or the Nucleus objects)
        with_reverse : bool
            do we include reverse rates?
        print_warning : bool
            if ``True``, then print a warning if one of the input
            nuclei is not linked.

        Returns
        -------
        Library

        """

        nucleus_set = set(Nucleus.cast_list(nuclist))

        # Discard rates with nuclei that are not in nucleus_set
        filtered_rates = []
        for r in self.get_rates():
            include = True
            for nuc in r.reactants:
                if nuc not in nucleus_set:
                    include = False
                    break
            for nuc in r.products:
                if nuc not in nucleus_set:
                    include = False
                    break
            if not with_reverse and r.derived_from_inverse:
                include = False
            if include:
                filtered_rates.append(r)

        # create a new library containing the filtered rates
        new_lib = Library(rates=filtered_rates)

        # print out a warning if one of the input nuclei is not linked
        if print_warning:
            lib_nuclei = new_lib.get_nuclei()
            for nuc in nucleus_set:
                if nuc not in lib_nuclei:
                    print(f"warning: {nuc} was not able to be linked in {self.__class__.__name__}")

        return new_lib

    def filter(self, filter_spec):
        """Filter the rates in the library based on a set of rules.

        Parameters
        ----------
        filter_spec : RateFilter, list
            a filter (or list of filters) to apply to the library
            to define a subset of rates.

        Returns
        -------
        Library

        """
        if isinstance(filter_spec, RateFilter):
            filter_specifications = [filter_spec]
        else:
            filter_specifications = list(filter_spec)
        matching_rates = {}
        for rid, r in self._rates.items():
            for f in filter_specifications:
                if f.matches(r):
                    matching_rates[rid] = r
                    break
        if matching_rates:
            return Library(rates=matching_rates)
        return None

    def forward(self):
        """Select only the forward rates, discarding the inverse rates
        obtained by detailed balance.  Note: "forward" here means
        that it is not a reverse rate derived from detailed balance,
        and does not necessarily mean Q > 0.

        Returns
        -------
        Library

        """

        only_fwd_filter = RateFilter(derived_from_inverse=False)
        only_fwd = self.filter(only_fwd_filter)
        return only_fwd

    def backward(self):
        """Select only the reverse rates, obtained by detailed
        balance.  Note: "reverse" here means that it was derived
        by detailed balance, and not that Q < 0.

        Returns
        -------
        Library

        """

        only_bwd_filter = RateFilter(derived_from_inverse=True)
        only_bwd = self.filter(only_bwd_filter)
        return only_bwd

    def forward_for_detailed_balance(self, *, use_unreliable_spins=True):
        """Loop over the forward rates (as filtered by
        :py:meth:`.forward`) and return those that can be used to
        derive reverse rates via detailed balance.  This means that
        they cannot be tabular or weak rates.

        Parameters
        ----------
        use_unreliable_spins : bool
            Do we use spin data that is not marked as reliable in the
            Nubase nuclear data evaluations?

        Returns
        -------
        Library

        """

        collect_rates = []
        onlyfwd = self.forward()
        if onlyfwd is None:
            return Library()

        for r in onlyfwd.get_rates():

            try:
                DerivedRate(source_rate=r, use_pf=False, use_unreliable_spins=use_unreliable_spins)
            except ValueError:
                continue
            else:
                collect_rates.append(r)

        return Library(rates=collect_rates)

    def derived_backward(self, use_pf=False, use_unreliable_spins=True):
        """Loop over all of the forward rates that can be used to
        derive inverse rates (as returned by
        :py:meth:`.forward_for_detailed_balance`) and derive the
        inverses, potentially taking into account the partition
        function and recomputing Q.

        Parameters
        ----------
        use_pf : bool
            do we use the temperature-dependent partition function?

        Returns
        -------
        Library

        """

        derived_rates = []
        onlyfwd = self.forward_for_detailed_balance(use_unreliable_spins=use_unreliable_spins)

        for r in onlyfwd.get_rates():
            try:
                i = DerivedRate(source_rate=r, use_pf=use_pf, use_unreliable_spins=use_unreliable_spins)
            except ValueError:
                continue
            else:
                derived_rates.append(i)

        onlybwd = Library(rates=derived_rates)
        return onlybwd


class RateFilter:
    """A RateFilter filters out a specified rate or set of rates
    A RateFilter stores selection rules specifying a rate or group of
    rates to assist in searching for rates stored in a Library.

    Parameters
    ----------
    reactants : str, Nucleus, Iterable(Nucleus, str)
        the allowed reactant nuclei of the rates
    products :  str, Nucleus, Iterable(Nucleus, str)
        the allowed products of the rates
    exact : bool
        if ``True``, products or reactants must match exactly.
        if ``False``, then all products or reactants must be found
        in a comparison rate, but the comparison may contain
        additional products or reactants
    reverse : bool
        if ``True``, only match reverse-derived rates
        if ``False``, only match directly-derived rates
        if None, you don't care, match both
    endpoint : Nucleus, str
        The heaviest nucleus to keep in the library
    min_reactants : int
        match Rates that have at least this many reactants
    min_products : int
        match Rates that have at least this many products
    max_reactants : int
        match Rates that have no more than this many reactants
    max_products : int
        match Rates that have no more than this many products
    filter_function : Callable
        a function (``Rate`` -> ``bool``) that can take a single rate
        as an argument may be used to specify additional criteria,
        returning ``True`` if the rate meets all of them, ``False``
        otherwise

    Examples
    --------
    Create a filter that finds all proton capture and proton-burning reactions
    in a ``Library`` instance ``my_library``:

    >>> pcap_filter = RateFilter(reactants='p', exact=False)
    >>> pcap_library = my_library.filter(pcap_filter)

    or you can use ``Nucleus``:

    >>> pcap_filter = RateFilter(reactants=Nucleus('p'), exact=False)
    >>> pcap_library = my_library.filter(pcap_filter)

    Create a filter that finds O16(g,a)C12.  Note:

    * photons/gammas are not treated as nuclides, so they cannot be
      a reactant or product
    * this rate is in the ReacLib library used here as
      O16 --> He4 + C12 --- you need to know how your library treats rates

    >>> cago_filter = RateFilter(reactants='o16', products=['c12', 'a'])
    >>> cago_library = my_library.filter(cago_filter)

    """

    def __init__(self, reactants=None, products=None, exact=True,
                 derived_from_inverse=None, endpoint=None,
                 min_reactants=None, max_reactants=None,
                 min_products=None, max_products=None, filter_function=None):
        self.reactants = []
        self.products = []
        self.exact = exact
        self.derived_from_inverse = derived_from_inverse
        if endpoint is not None:
            self.endpoint = Nucleus.cast(endpoint)
        else:
            self.endpoint = None
        self.min_reactants = min_reactants
        self.min_products = min_products
        self.max_reactants = max_reactants
        self.max_products = max_products
        self.filter_function = filter_function

        if reactants:
            self.reactants = Nucleus.cast_list(reactants, allow_single=True)
        if products:
            self.products = Nucleus.cast_list(products, allow_single=True)

    @staticmethod
    def _contents_equal(a, b):
        """
        Return True if the contents of a and b exactly match, ignoring ordering.
        If either a or b is None, return True only if both a and b are None.
        """
        if a and b:
            return len(a) == len(b) and sorted(a) == sorted(b)
        return (not a) and (not b)

    @staticmethod
    def _compare_nuclides(test, reference, exact=True):
        """Compare nuclides.  If an exact match is desired, test and
        reference should exactly match, ignoring ordering.  Otherwise,
        return True only if every element of test appears at least one
        time in reference.

        Parameters
        ----------
        test : Iterable(Nucleus)
            list of nuclei we want to compare
        reference : Iterable(Nucleus)
            list of nuclei we are comparing to
        exact : bool
            do we require an exact match (ignoring ordering)?
            or do we only want to ensure that every ``Nucleus``
            in ``test`` appears at least once in ``reference``?

        Returns
        -------
        bool

        """
        matches = True
        if exact:
            matches = RateFilter._contents_equal(test, reference)
        else:
            for nuc in test:
                if nuc not in reference:
                    matches = False
                    break
        return matches

    def matches(self, r):
        """Given a Rate r, see if it matches this RateFilter.

        Parameters
        ----------
        r : Rate
            the rate we are looking for

        Returns
        -------
        bool

        """
        # do cheaper checks first
        matches_reverse = True
        matches_endpoint = True
        matches_min_reactants = True
        matches_min_products = True
        matches_max_reactants = True
        matches_max_products = True
        if isinstance(self.derived_from_inverse, bool):
            matches_reverse = self.derived_from_inverse == r.derived_from_inverse
        if isinstance(self.min_reactants, int):
            matches_min_reactants = len(r.reactants) >= self.min_reactants
        if isinstance(self.min_products, int):
            matches_min_products = len(r.products) >= self.min_products
        if isinstance(self.max_reactants, int):
            matches_max_reactants = len(r.reactants) <= self.max_reactants
        if isinstance(self.max_products, int):
            matches_max_products = len(r.products) <= self.max_products
        if isinstance(self.endpoint, Nucleus):
            matches_endpoint = (max(n.Z for n in r.reactants + r.products) <= self.endpoint.Z and
                                max(n.A for n in r.reactants + r.products) <= self.endpoint.A)
        # exit early if any of these checks failed
        if not (matches_reverse and matches_endpoint and
                matches_min_reactants and matches_min_products and
                matches_max_reactants and matches_max_products):
            return False
        # now do more expensive checks, and exit immediately if any fail
        if self.reactants:
            if not self._compare_nuclides(self.reactants, r.reactants, self.exact):
                return False
        if self.products:
            if not self._compare_nuclides(self.products, r.products, self.exact):
                return False
        if self.filter_function is not None:
            if not self.filter_function(r):
                return False
        return True

    def invert(self):
        """Return a RateFilter matching the inverse rate.

        Returns
        -------
        RateFilter

        """
        newfilter = RateFilter(reactants=self.products,
                               products=self.reactants,
                               exact=self.exact,
                               derived_from_inverse=self.derived_from_inverse,
                               endpoint=self.endpoint,
                               min_reactants=self.min_products,
                               max_reactants=self.max_products,
                               min_products=self.min_reactants,
                               max_products=self.max_reactants)
        return newfilter


class ReacLibLibrary(Library):
    """Create a :py:class:`Library` containing all of the rates in the
    latest stored version of the ReacLib library.

    Parameters
    ----------
    libfile : str
        The name of the ReacLib database file

    """

    def __init__(self, *, libfile='reaclib_default2_20250330'):

        super().__init__()
        library_file = _find_rate_file(libfile)
        self._read_library_file(library_file)

    def _read_library_file(self, library_file):
        # loop through library file, read lines

        library_source_lines = collections.deque()

        with library_file.open("r") as flib:
            for line in flib:
                ls = line.rstrip('\n')
                if ls.strip():
                    library_source_lines.append(ls)

        # identify distinct rates from library lines
        current_chapter = None
        while True:
            if len(library_source_lines) == 0:
                break

            # Check to see if there is a chapter ID, if not then use current_chapter
            # (for Reaclib v1 formatted library files)
            line = library_source_lines[0].strip()
            chapter = None
            if line in ('t', 'T'):
                raise ValueError("tabular chapter not supported")

            try:
                chapter = int(line)
            except (TypeError, ValueError):
                # we can't interpret line as a chapter so use current_chapter
                assert current_chapter, f'malformed library file {library_file}, cannot identify chapter.'
                chapter = current_chapter
            else:
                library_source_lines.popleft()
            current_chapter = chapter

            rlines = None
            rate_type = None
            rlines = [library_source_lines.popleft() for i in range(3)]
            rate_type = "reaclib"
            if rlines:
                sio = io.StringIO('\n'.join([f'{chapter}'] + rlines))
                try:
                    if rate_type == "reaclib":
                        r = ReacLibRate.from_file(rfile=sio)
                    else:
                        raise NotImplementedError("rate not implemented")
                except UnsupportedNucleus:
                    pass
                else:
                    rid = r.id
                    if rid in self._rates:
                        self._rates[rid] = self._rates[rid] + r
                    else:
                        self._rates[rid] = r

    def write_to_file(self, filename, *, prepend_rates_dir=False):
        """Write the library out to a file of the given name in
        Reaclib format.

        Parameters
        ----------
        filename : str or pathlib.Path
            The filename to use for the library
        prepend_rates_dir : bool
            If ``True``, then output to the pynucastro rate file
            directory.

        """

        filename = Path(filename)
        if prepend_rates_dir:
            filename = get_rates_dir() / filename

        with filename.open("w") as f:
            for rate in self.get_rates():
                rate.write_to_file(f)


class TabularWeakLibrary(Library):
    """Create a :py:class:`Library` containing all of the tabular
    rates we know (excluding duplications) across multiple sources.

    Parameters
    ----------
    ordering : list of str
        The list of sources of the rates from lowest to highest
        precedence.  We will read from the first source, and then for
        any later sources, for any duplicate rates, we will replace
        the existing rate with the version from the higher-priority
        library.  The default ordering is ``["ffn", "oda", "pruet_fuller",
        "langanke", "suzuki"]``

    """

    lib_path = Path(__file__).parents[1]/"data/tabular"

    def __init__(self, ordering=None):
        # find all of the tabular rates that pynucastro knows about
        # we'll assume that these are of the form *betadecay.dat or
        # *electroncapture.dat

        if ordering is None:
            ordering = ["ffn", "oda", "pruet_fuller", "langanke", "suzuki"]

        self.ordering = ordering

        trates = []
        for source in self.ordering:
            source_dir = self.lib_path / Path(source)
            for _, _, filenames in sorted(walk(source_dir)):
                for f in sorted(filenames):
                    if f.endswith("electroncapture.dat") or f.endswith("betadecay.dat"):
                        r = TabularWeakRate(rfile=source_dir / f)
                        if r in trates:
                            # we are looping over the various libraries in order
                            # from lowest precedence to highest.  So if the rate
                            # exists, then delete it and add this one.  Since
                            # matching only looks at reactants and products, we
                            # can use the new r for both deleting a adding
                            trates.remove(r)
                        trates.append(r)

        Library.__init__(self, rates=trates)

    def plot_coverage_map(self, size=(1600, 800), dpi=100,
                          label_size=16, legend_size=18, title_size=20,
                          outfile=None):
        """Plot all available tabular weak rate coverage
        by plotting the reactant of the rate. This produces
        two panels, one for ϐ- decay and positron capture rates,
        and another for ϐ+ decay and electron capture rates.
        The order at which rates are plotted is based on ordering
        when TabularWeakLibrary instance is created.

        Parameters
        ----------
        size : (tuple, list)
            (width, height) of the plot in pixels
        dpi : int
            dots per inch used with size to set output image size
        label_size : int
            size of the label
        legend_size : int
            size of the legend
        title_size : int
            size of the title shown in the panel
        outfile : str
            output name of the plot (extension determines the type)

        Returns
        -------
        matplotlib.figure.Figure

        """

        fig, axs = plt.subplots(1, 2, sharex=True, sharey=True,
                                figsize=(size[0]/dpi, size[1]/dpi))

        # classify all tabular weak rates via its source
        weaktab_dict = collections.defaultdict(list)
        for r in self.get_rates():
            weaktab_dict[r.src].append(r)

        # dictionary to give better label names
        label_dict = {"ffn": "FFN",
                      "oda": "Oda",
                      "pruet_fuller": "Pruet & Fuller",
                      "langanke": "Langanke",
                      "suzuki": "Suzuki"}

        # Plot all weak rates
        for label in self.ordering:
            rates = weaktab_dict.get(label)

            # Classify into (ϐ- decay and positron capture rates)
            # and (ϐ+ decay and electron capture rates).
            betam_rates = [r for r in rates if r.weak_type.startswith("beta")]
            elec_rates = [r for r in rates if r.weak_type.startswith("electron")]

            plot_label = label_dict.get(label)
            axs[0].scatter([r.reactants[0].N for r in betam_rates],
                           [r.reactants[0].Z for r in betam_rates],
                           marker="s", label=plot_label)
            axs[1].scatter([r.reactants[0].N for r in elec_rates],
                           [r.reactants[0].Z for r in elec_rates],
                           marker="s", label=plot_label)

        # Find stable nuclei in reaclib
        stable_nuc = set()
        rl = ReacLibLibrary()
        for r in rl.get_rates():
            for reactant in r.reactants:
                if reactant.tau == "stable":
                    stable_nuc.add(reactant)

        # find x-y limit
        high_Z = max(r.products[0].Z for r in self.get_rates())
        high_N = max(r.products[0].N for r in self.get_rates())
        max_size = 5 * (max(high_Z, high_N) // 5 + 1)

        for ax in axs:
            ax.scatter([nuc.N for nuc in stable_nuc], [nuc.Z for nuc in stable_nuc],
                       marker="s", facecolors="none", edgecolors="k", label="Stable")

            # Plot Z = N line
            ax.plot([0, max_size], [0, max_size],
                    ls="--", color="k", alpha=0.9)
            ax.text(0.75*max_size, 0.75*max_size, r"$Z=N$",
                    fontsize=label_size, rotation=45, ha="center", va="bottom")

        # Plot magic number lines
        magic_numbers = [2, 8, 20, 28, 50, 82, 126]
        vertical_position = {2: ((2, 2), (0, 10)),
                             8: ((8, 8), (0, 24)),
                             20: ((20, 20), (5, 32)),
                             28: ((28, 28), (12, 38)),
                             50: ((50, 50), (18, 52)),
                             82: ((82, 82), (25, 55))}
        horizontal_position = {2: ((0, 10), (2, 2)),
                               8: ((0, 24), (8, 8)),
                               20: ((5, 42), (20, 20)),
                               28: ((16, 52), (28, 28))}

        for m in magic_numbers:
            if m > max_size:
                continue
            try:
                for ax in axs:
                    # Draw vertical line
                    ax.plot(vertical_position[m][0], vertical_position[m][1], ls=":",
                            color="gray", alpha=0.7)

                    # Add labeling
                    ax.text(vertical_position[m][0][1], vertical_position[m][1][1],
                            f"{m}", color="k", va="bottom", ha="center", fontsize=label_size)

                    # Draw horizontal line
                    ax.plot(horizontal_position[m][0], horizontal_position[m][1], ls=":",
                            color="gray", alpha=0.7)

                    # Add labeling
                    ax.text(horizontal_position[m][0][1], horizontal_position[m][1][1],
                            f"{m}", color="k", va="center", ha="left", fontsize=label_size)

            except KeyError:
                continue

        for ax in axs:
            ax.set_xlim(-1, max_size)
            ax.set_ylim(-1, max_size)
            ax.set_aspect("equal")
            ax.tick_params(which="both", direction="in",
                           labelsize=label_size, size=6,
                           top=True, left=True, bottom=True, right=True)

        # Add title label for each panel
        axs[0].text(0.1, 0.9, r"$\beta^{-}$ decay + $e^{+}$ capture",
                transform=axs[0].transAxes, ha="left", va="top", fontsize=title_size,
                bbox={"facecolor": "white", "edgecolor": "black", "linewidth": 1.2,
                      "boxstyle": "square,pad=0.5"})
        axs[1].text(0.1, 0.9, r"$\beta^{+}$ decay + $e^{-}$ capture",
                transform=axs[1].transAxes, ha="left", va="top", fontsize=title_size,
                bbox={"facecolor": "white", "edgecolor": "black", "linewidth": 1.2,
                      "boxstyle": "square,pad=0.5"})

        axs[0].set_ylabel("Z", fontsize=label_size)
        for ax in axs:
            ax.set_xlabel("N", fontsize=label_size)

        # single legend for whole figure
        handles, labels = axs[0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="upper center",
                   ncol=len(weaktab_dict)+1, frameon=False, fontsize=legend_size)

        fig.subplots_adjust(top=0.95, wspace=0.05)

        if outfile is not None:
            fig.savefig(outfile, dpi=dpi)

        return fig


class StarLibLibrary(Library):
    """Create a :py:class:`Library` containing tabulated rates (excluding
    isomers of 'al26') as described in the Starlib Library.

    Parameters
    ----------
    seed : int
        Rates in StarLibLibrary are sampled from a lognormal distribution
        upon creation. This argument seeds the rng necessary to carry out
        sampling. If no seed is proved then rates will return median
        values.

    """

    file_path = Path(__file__).parents[1]/"data/starlib.dat.bz2"
    INTERACTION_MAP = {1: (1, 1), 2: (1, 2), 3: (1, 3), 4: (2, 1),
                       5: (2, 2), 6: (2, 3), 7: (2, 4), 8: (3, 1),
                       9: (3, 2), 10: (4, 2), 11: (1, 4)}
    NLINES = 60
    UNSUPPORTED_NUCLIDES = frozenset(["al-6", "al*6", "al01", "al02", "al03"])

    def __init__(self, seed=None):
        rates = []

        # Initialize rng for rate sampling
        rng = None
        self.seed = seed
        if seed is not None:
            rng = np.random.default_rng(seed=self.seed)

        # Read data
        with bz2.open(self.file_path, mode="rt") as f:
            for header in f:
                # Read header and relevant info
                rate_info = self.parse_header(header)

                # Skip unsupported al26 rates
                if any(nuc in self.UNSUPPORTED_NUCLIDES for nuc in rate_info["nuclides"]):
                    for _ in islice(f, self.NLINES):
                        pass
                    continue

                # Parse each 60-row numeric block in one numpy call instead of
                # splitting and converting every line in Python.
                # here islice does a lazy read from the file object
                block = np.fromstring("".join(islice(f, self.NLINES)), sep=" ")
                if block.size != 3 * self.NLINES:
                    raise ValueError(f"incomplete STARLIB data block for header: {header!r}")
                block = block.reshape(self.NLINES, 3)

                # Sometimes there are 0 rates in the original data
                # These are likely placeholders values.
                # So including them is not physical and messes up interpolation
                positive = block[:, 1] > 0.0
                log_block = np.log(block[positive])
                log_t9 = log_block[:, 0]
                log_rate = log_block[:, 1]
                sigma = log_block[:, 2]

                # Create rate
                p = 0.0 if rng is None else rng.normal()
                rate = StarLibRate(log_t9, log_rate, sigma, p=p,
                                   reactants=rate_info["reactants"],
                                   products=rate_info["products"],
                                   Q=rate_info["Q"],
                                   labelprops=rate_info["labelprops"])

                rates.append(rate)

        super().__init__(rates=rates)

    def parse_header(self, line):
        """Starlib provides its data in blocks where each block consists of
        a header followed by a 60 row grid of temperature, median rate and factor
        uncertainty. This method parses the header and returns a dict containing
        reactants, products, Q and more.

        Parameters
        ----------
        line: str
            header that is to be parsed

        """
        interaction_type = int(line[0:2])
        nreactants, nproducts = self.INTERACTION_MAP[interaction_type]
        nnuc = nreactants + nproducts

        begin_idx = 5
        nuclides = []
        for i in range(nnuc):
            nuclide = line[begin_idx + i * 5: begin_idx + (i+1) * 5]
            nuclides.append(nuclide.strip())

        reactants = nuclides[:nreactants]
        products = nuclides[nreactants:]

        #In accordance with STARLIB documentation
        labelprops = line[43:48]
        Q_val = float(line[53:65].strip())

        return {"interaction_type": interaction_type,
                "reactants": reactants,
                "products": products,
                "nuclides": nuclides,
                "labelprops": labelprops,
                "Q": Q_val}

    def resample(self, seed=None):
        """Resample rates

        Parameters
        ----------
        seed: int
            Seed for resampling. If no seed is provided then
            an arbitrary seed is used.
        """
        if seed is None:
            # arbitrarily chosen
            seed = np.random.default_rng().integers(1.e6)
        self.seed = seed
        rng = np.random.default_rng(seed=self.seed)

        for rate in self._rates.values():
            rate.sample_data(p=rng.normal())

    def unsample(self):
        """Restore rates to median values."""
        for rate in self._rates.values():
            rate.sample_data()


class SuzukiLibrary(TabularWeakLibrary):
    """Create a :py:class:`Library` containing all of the tabular
    rates inside the "suzuki" subdirectory.

    """

    def __init__(self):
        super().__init__(ordering=["suzuki"])


class LangankeLibrary(TabularWeakLibrary):
    """Create a :py:class:`Library` containing all of the tabular
    rates inside the "langanke" subdirectory.

    """

    def __init__(self):
        super().__init__(ordering=["langanke"])


class PruetFullerLibrary(TabularWeakLibrary):
    """Create a :py:class:`Library` containing all of the tabular
    rates inside the "pruet_fuller" subdirectory.

    """

    def __init__(self):
        super().__init__(ordering=["pruet_fuller"])


class FFNLibrary(TabularWeakLibrary):
    """Create a :py:class:`Library` containing all of the tabular
    rates inside the "ffn" subdirectory.

    """

    def __init__(self):
        super().__init__(ordering=["ffn"])


class OdaLibrary(TabularWeakLibrary):
    """Create a :py:class:`Library` containing all of the tabular
    rates inside the "oda" subdirectory.

    """

    def __init__(self):
        super().__init__(ordering=["oda"])


def full_library():
    """Return a Library with every rate known to pynucastro.
    This will include a lot of duplicate rates (same process
    but from different sources).

    Returns
    -------
    Library

    """

    lib = Library()
    lib += ReacLibLibrary()
    lib += StarLibLibrary()
    lib += FFNLibrary()
    lib += OdaLibrary()
    lib += PruetFullerLibrary()
    lib += LangankeLibrary()
    lib += SuzukiLibrary()

    # discover the alternate rates from the module directly
    rate_classes = [
        cls for _, cls in inspect.getmembers(alternate_rates, inspect.isclass)
        if cls.__module__ == alternate_rates.__name__
    ]

    for rate in rate_classes:
        lib.add_rate(rate())

    return lib
