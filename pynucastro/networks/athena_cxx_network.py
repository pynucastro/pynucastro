"""Support for a pure C++ reaction network.  These functions will
write the C++ code necessary to integrate a reaction network
comprised of the rates that are passed in.

"""


import re
import sys
import textwrap
from pathlib import Path

import sympy

from pynucastro.constants import constants
from pynucastro.networks.rate_collection import RateCollection
from pynucastro.networks.sympy_network_support import SympyRates


class AthenaKNetwork(RateCollection):
    """AthenaK C++ network template.  This takes the same arguments as
    :py:class:`RateCollection
    <pynucastro.networks.rate_collection.RateCollection>` and
    interprets the collection of rates and nuclei to produce the C++
    code needed to integrate the network.

    Currently, only the ReacLib rates in the network are written.

    """

    def __init__(self, *args, **kwargs):

        super().__init__(*args, **kwargs)

        # Get the template files for writing this network code
        self.template_files = self._get_template_files()

        self.symbol_rates = SympyRates()

        self.ydot_out_result = None
        self.solved_ydot = False
        self.jac_out_result = None
        self.solved_jacobian = False

        self.device_managed_specifier = "KOKKOS_INLINE_FUNCTION"
        self.dtype = "Real"

        # a dictionary of functions to call to handle specific parts
        # of the C++ template
        self.ftags = {}
        self.ftags['<inuc>'] = self._fill_inuc
        self.ftags['<numspec>'] = self._fill_numspec
        self.ftags['<aion>'] = self._fill_aion
        self.ftags['<aion_inv>'] = self._fill_aion_inv
        self.ftags['<dm>'] = self._fill_dm
        self.ftags['<zion>'] = self._fill_zion
        self.ftags['<spec_names>'] = self._fill_spec_names
        self.ftags['<mion>'] = self._fill_mion
        self.ftags['<reaclib_rate_functions>'] = self._reaclib_rate_functions
        self.ftags['<rate_declarations>'] = self._rate_declarations
        self.ftags['<rate_calls>'] = self._rate_calls
        self.ftags['<ye>'] = self._ye
        self.ftags['<ydot>'] = self._ydot
        self.ftags['<ydot_dt>'] = self._ydot_dt
        self.ftags['<jacnuc>'] = self._jacnuc
        self.indent = '  '

    def _get_template_files(self):
        # This method returns a list of paths to the template files.

        path = self.pynucastro_dir/"templates/athena-cxx-network"
        return sorted(path.glob("*.template"))

    def get_indent_amt(self, l, k):
        """Determine the amount of spaces to indent a line.  This
        looks for a string of the form "<key>(#)", where # is the a
        number that is the amount of indent.

        Parameters
        ----------
        l : str
            a line from a template file to check for an indent
        k : str
            a keyword of the form "<key>" that appears in the line

        Returns
        -------
        int

        """

        rem = re.match(r'\A'+k+r'\(([0-9]*)\)\Z', l)
        return int(rem.group(1))

    def _write_network(self, odir=None):
        """Output the RHS, jacobian and ancillary files for the system
        of ODEs that this network describes, using the template files.

        """
        # pylint: disable=arguments-differ

        # Prepare RHS and Jacobian terms
        if not self.solved_ydot:
            self.compose_ydot()
        if not self.solved_jacobian:
            self.compose_jacobian()

        # Prepare the output directory
        if odir is not None:
            odir = Path(odir)
            if not odir.is_dir():
                try:
                    odir.mkdir()
                except OSError:
                    sys.exit(f"unable to create directory {odir}")

        # Process template files
        for tfile in self.template_files:
            outfile = tfile.name.replace('.template', '')
            if odir is not None:
                outfile = odir/outfile

            with open(tfile, encoding="utf-8") as ifile, open(outfile, "w", encoding="utf-8") as of:
                for l in ifile:
                    ls = l.strip()
                    foundkey = False
                    for k, func in self.ftags.items():
                        if k in ls:
                            foundkey = True
                            n_indent = self.get_indent_amt(ls, k)
                            func(n_indent, of)
                    if not foundkey:
                        of.write(l)

    def compose_ydot(self):
        """Create the expressions for dY/dt for each nucleus, where Y
        is the molar fraction.  Only the ReacLib rates are included.

        This stores the result in a dict where the key is a
        :py:class:`Nucleus <pynucastro.nucdata.nucleus.Nucleus>`, and
        the value is a list of tuples, with the forward-reverse pairs
        of a rate

        """

        def term(rate, nuc):
            if rate is None or rate not in self.reaclib_rates:
                return None
            return self.symbol_rates.ydot_term_symbol(rate, nuc)

        ydot = {}
        for n in self.unique_nuclei:
            pairs = [(term(rp.forward, n), term(rp.reverse, n))
                     for rp in self.nuclei_rate_pairs[n]]
            # skip the pairs that don't change this nucleus
            ydot[n] = [p for p in pairs if p != (None, None)]

        self.ydot_out_result = ydot
        self.solved_ydot = True

    def compose_jacobian(self):
        """Create the Jacobian matrix, df/dY, where f is a dY/dt and Y
        is a molar fraction.  Only the ReacLib rates are included, and
        the electron fraction is held fixed.

        The Jacobian is stored as a dict where the key is a tuple of
        :py:class:`Nucleus <pynucastro.nucdata.nucleus.Nucleus>`
        objects, (ni, nj), for the derivative of dY(ni)/dt with
        respect to Y(nj).  Null entries are stored as ``None``.

        """

        jac = {}
        for ni in self.unique_nuclei:
            for nj in self.unique_nuclei:
                jac_sym = None
                for r in self.reaclib_rates:
                    # only the reactants appear in the rate's ydot term
                    if nj not in r.reactants:
                        continue
                    term, is_null = self.symbol_rates.jacobian_term_symbol(r, ni, nj)
                    if not is_null:
                        jac_sym = term if jac_sym is None else jac_sym + term
                jac[ni, nj] = jac_sym

        self.jac_out_result = jac
        self.solved_jacobian = True

    def _fill_inuc(self, n_indent, of):
        # these index arrays of size NSPECIES, so they are 0-based
        for i, nuc in enumerate(self.unique_nuclei):
            cont = "," if i < len(self.unique_nuclei) - 1 else ""
            of.write(f'{self.indent*n_indent}i{nuc.short_spec_name} = {i}{cont}\n')

    def _fill_numspec(self, n_indent, of):
        of.write(f'{self.indent*n_indent}constexpr int NSPECIES = {len(self.unique_nuclei)};\n')

    def _fill_aion(self, n_indent, of):
        for i, nuc in enumerate(self.unique_nuclei):
            cont = "," if i < len(self.unique_nuclei) - 1 else ""
            of.write(f'{self.indent*n_indent}{nuc.A:.1f}{cont}  // {i} : {nuc.cindex()}\n')

    def _fill_aion_inv(self, n_indent, of):
        for i, nuc in enumerate(self.unique_nuclei):
            cont = "," if i < len(self.unique_nuclei) - 1 else ""
            of.write(f'{self.indent*n_indent}1.0/{nuc.A:.1f}{cont}  // {i} : {nuc.cindex()}\n')

    def _fill_dm(self, n_indent, of):
        for i, nuc in enumerate(self.unique_nuclei):
            cont = "," if i < len(self.unique_nuclei) - 1 else ""
            of.write(f'{self.indent*n_indent}{nuc.dm}{cont}  // {i} : {nuc.cindex()}\n')

    def _fill_zion(self, n_indent, of):
        for i, nuc in enumerate(self.unique_nuclei):
            cont = "," if i < len(self.unique_nuclei) - 1 else ""
            of.write(f'{self.indent*n_indent}{nuc.Z:.1f}{cont}  // {i} : {nuc.cindex()}\n')

    def _fill_spec_names(self, n_indent, of):
        for i, nuc in enumerate(self.unique_nuclei):
            cont = "," if i < len(self.unique_nuclei) - 1 else ""
            of.write(f'{self.indent*n_indent}"{nuc.cindex()}"{cont}  // {i}\n')

    def _fill_mion(self, n_indent, of):
        for i, nuc in enumerate(self.unique_nuclei):
            cont = "," if i < len(self.unique_nuclei) - 1 else ""
            of.write(f'{self.indent*n_indent}{nuc.A_nuc * constants.m_u_C18}{cont}  // {i} : {nuc.cindex()}\n')

    def _write_rate_functions(self, n_indent, of, rates):
        """Write C++ rate functions with the network's type,
        specifiers, and indentation.

        """

        for r in rates:
            fstr = r.function_athena_string_cxx(dtype=self.dtype,
                                                specifiers=self.device_managed_specifier)
            indented_fstr = textwrap.indent(fstr, self.indent * n_indent)
            of.write(indented_fstr)

    def _reaclib_rate_functions(self, n_indent, of):
        self._write_rate_functions(n_indent, of, self.reaclib_rates)

    def _rate_declarations(self, n_indent, of):
        idnt = self.indent * n_indent
        for i, r in enumerate(self.reaclib_rates):
            if i > 0:
                of.write("\n")
            of.write(f"{idnt}{self.dtype} k_{r.fname} = 0.0;\n")
            of.write(f"{idnt}{self.dtype} k_{r.fname}_dt = 0.0;\n")

    def _rate_calls(self, n_indent, of):
        for r in self.reaclib_rates:
            of.write(f"{self.indent*n_indent}rate_{r.fname}(tfactors, k_{r.fname}, k_{r.fname}_dt);\n")

    def _ye(self, n_indent, of):
        # the electron fraction is only needed for electron captures
        if not any(r.use_ye_weighting for r in self.reaclib_rates):
            return
        idnt = self.indent * n_indent
        of.write("\n")
        of.write(f"{idnt}// Electron fraction, for the electron-capture rates\n")
        of.write(f"{idnt}{self.dtype} ye = 0.0;\n")
        of.write(f"{idnt}for (int n=0; n<NSPECIES; n++) {{\n")
        of.write(f"{idnt}{self.indent}ye += zion(n) * Y[n];\n")
        of.write(f"{idnt}}}\n")

    def _write_ydot(self, n_indent, of, name, *, temp_deriv=False):
        """Write the expressions for dY/dt, or for its temperature
        derivative at constant density and composition, into the C++
        array `name`.

        """

        def cxx(term):
            code = sympy.cxxcode(term, precision=15, standard="c++11")
            return self.symbol_rates.cxxify_athena(code, temp_deriv=temp_deriv)

        idnt = self.indent * n_indent
        for i, n in enumerate(self.unique_nuclei):
            if i > 0:
                of.write("\n")
            lhs = f"{idnt}{name}[i{n.short_spec_name}] ="
            if not self.ydot_out_result[n]:
                of.write(f"{lhs} 0.0;\n")
                continue

            # keep the forward and reverse terms together, since they
            # nearly cancel close to equilibrium
            pairs = []
            for pair in self.ydot_out_result[n]:
                terms = [cxx(t) for t in pair if t is not None]
                pairs.append(f"({' + '.join(terms)})" if len(terms) == 2 else terms[0])

            sep = f" +\n{idnt}{2*self.indent}"
            of.write(f"{lhs}\n{idnt}{2*self.indent}{sep.join(pairs)};\n")

    def _ydot(self, n_indent, of):
        self._write_ydot(n_indent, of, "ydot_nuc")

    def _ydot_dt(self, n_indent, of):
        self._write_ydot(n_indent, of, "ydot_nuc_dt", temp_deriv=True)

    def _jacnuc(self, n_indent, of):
        idnt = self.indent * n_indent
        for i, ((ni, nj), jac_sym) in enumerate(self.jac_out_result.items()):
            if i > 0:
                of.write("\n")

            jvalue = "0.0"
            if jac_sym is not None:
                jvalues = []
                for k, term in enumerate(jac_sym.as_ordered_terms()):
                    sign = ""
                    if k > 0:
                        sign = "+ "
                        if term.could_extract_minus_sign():
                            sign = "- "
                            term = -term
                    code = sympy.cxxcode(term, precision=15, standard="c++11")
                    jvalues.append(sign + self.symbol_rates.cxxify_athena(code))
                jvalue = ("\n" + idnt + " "*len("scratch = ")).join(jvalues)

            of.write(f"{idnt}scratch = {jvalue};\n")
            of.write(f"{idnt}J[i{ni.short_spec_name}][i{nj.short_spec_name}] = scratch;\n")
