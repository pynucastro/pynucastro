# unit tests for the AthenaK C++ network
import io
import re

import pytest

from pynucastro import Composition, networks
from pynucastro.rates.rate import ThermoState

# hand-written AthenaK implementation of the rates
REFERENCE = """
KOKKOS_INLINE_FUNCTION
void rate_C12_He4_to_O16_reaclib(const tf_t& tfactors, Real& rate, Real& drate_dT) {

  // C12 + He4 --> O16
  Real ln_set_rate{0.0};
  Real dln_set_rate_dT9{0.0};
  Real set_rate{0.0};

  // nac2
  ln_set_rate =  254.634 + -1.84097 * tfactors.T9i + 103.411 * tfactors.T913i + -420.567 * tfactors.T913
                       + 64.0874 * tfactors.T9 + -12.4624 * tfactors.T953 + 137.303 * tfactors.lnT9;

  dln_set_rate_dT9 =  1.84097 * tfactors.T9i * tfactors.T9i + -(1.0/3.0) * 103.411 * tfactors.T943i + (1.0/3.0) * -420.567 * tfactors.T923i
                            + 64.0874 + (5.0/3.0) * -12.4624 * tfactors.T923 + 137.303 * tfactors.T9i;

  // avoid underflows by zeroing rates in [0.0, 1.e-100]
  ln_set_rate = Kokkos::fmax(ln_set_rate, -230.0);
  set_rate = Kokkos::exp(ln_set_rate);
  rate += set_rate;
  drate_dT += set_rate * dln_set_rate_dT9 * 1.0e-9;

  // nac2
  ln_set_rate =  69.6526 + -1.39254 * tfactors.T9i + 58.9128 * tfactors.T913i + -148.273 * tfactors.T913
                       + 9.08324 * tfactors.T9 + -0.541041 * tfactors.T953 + 70.3554 * tfactors.lnT9;

  dln_set_rate_dT9 =  1.39254 * tfactors.T9i * tfactors.T9i + -(1.0/3.0) * 58.9128 * tfactors.T943i + (1.0/3.0) * -148.273 * tfactors.T923i
                            + 9.08324 + (5.0/3.0) * -0.541041 * tfactors.T923 + 70.3554 * tfactors.T9i;

  // avoid underflows by zeroing rates in [0.0, 1.e-100]
  ln_set_rate = Kokkos::fmax(ln_set_rate, -230.0);
  set_rate = Kokkos::exp(ln_set_rate);
  rate += set_rate;
  drate_dT += set_rate * dln_set_rate_dT9 * 1.0e-9;

  return;
}


KOKKOS_INLINE_FUNCTION
void rate_He4_He4_He4_to_C12_reaclib(const tf_t& tfactors, Real& rate, Real& drate_dT) {

  // 3 He4 --> C12
  Real ln_set_rate{0.0};
  Real dln_set_rate_dT9{0.0};
  Real set_rate{0.0};

  // fy05r
  ln_set_rate =  -11.7884 + -1.02446 * tfactors.T9i + -23.57 * tfactors.T913i + 20.4886 * tfactors.T913
                       + -12.9882 * tfactors.T9 + -20.0 * tfactors.T953 + -2.16667 * tfactors.lnT9;

  dln_set_rate_dT9 =  1.02446 * tfactors.T9i * tfactors.T9i + -(1.0/3.0) * -23.57 * tfactors.T943i + (1.0/3.0) * 20.4886 * tfactors.T923i
                                        + -12.9882 + (5.0/3.0) * -20.0 * tfactors.T923 + -2.16667 * tfactors.T9i;

  // avoid underflows by zeroing rates in [0.0, 1.e-100]
  ln_set_rate = Kokkos::fmax(ln_set_rate, -230.0);
  set_rate = Kokkos::exp(ln_set_rate);
  rate += set_rate;
  drate_dT += set_rate * dln_set_rate_dT9 * 1.0e-9;

  // fy05n
  ln_set_rate =  -0.971052 + -37.06 * tfactors.T913i + 29.3493 * tfactors.T913
                       + -115.507 * tfactors.T9 + -10.0 * tfactors.T953 + -1.33333 * tfactors.lnT9;

  dln_set_rate_dT9 =  + -(1.0/3.0) * -37.06 * tfactors.T943i + (1.0/3.0) * 29.3493 * tfactors.T923i
                                   + -115.507 + (5.0/3.0) * -10.0 * tfactors.T923 + -1.33333 * tfactors.T9i;

  // avoid underflows by zeroing rates in [0.0, 1.e-100]
  ln_set_rate = Kokkos::fmax(ln_set_rate, -230.0);
  set_rate = Kokkos::exp(ln_set_rate);
  rate += set_rate;
  drate_dT += set_rate * dln_set_rate_dT9 * 1.0e-9;

  // fy05r
  ln_set_rate =  -24.3505 + -4.12656 * tfactors.T9i + -13.49 * tfactors.T913i + 21.4259 * tfactors.T913
                       + -1.34769 * tfactors.T9 + 0.0879816 * tfactors.T953 + -13.1653 * tfactors.lnT9;


  dln_set_rate_dT9 =  4.12656 * tfactors.T9i * tfactors.T9i + -(1.0/3.0) * -13.49 * tfactors.T943i + (1.0/3.0) * 21.4259 * tfactors.T923i
                                     + -1.34769 + (5.0/3.0) * 0.0879816 * tfactors.T923 + -13.1653 * tfactors.T9i;

  // avoid underflows by zeroing rates in [0.0, 1.e-100]
  ln_set_rate = Kokkos::fmax(ln_set_rate, -230.0);
  set_rate = Kokkos::exp(ln_set_rate);
  rate += set_rate;
  drate_dT += set_rate * dln_set_rate_dT9 * 1.0e-9;

  return;
}
"""

# hand-written AthenaK right-hand side and Jacobian for He4, C12, O16
RHS_REFERENCE = """
void rhs_nuc(const Real &rho, const Real &temp, const Real X[], Real ydot_nuc[], Real ydot_nuc_dt[]) {

  tf_t tfactors = evaluate_tfactors(temp);

  Real k_C12_He4_to_O16_reaclib = 0.0;
  Real k_C12_He4_to_O16_reaclib_dt = 0.0;

  Real k_He4_He4_He4_to_C12_reaclib = 0.0;
  Real k_He4_He4_He4_to_C12_reaclib_dt = 0.0;

  rate_C12_He4_to_O16_reaclib(tfactors, k_C12_He4_to_O16_reaclib, k_C12_He4_to_O16_reaclib_dt);
  rate_He4_He4_He4_to_C12_reaclib(tfactors, k_He4_He4_He4_to_C12_reaclib, k_He4_He4_He4_to_C12_reaclib_dt);

  Real Y[NSPECIES];
  // Molar abundances from the mass fractions: Y[n] = X[n]/A[n].
  for (int n=0; n<NSPECIES; n++) {
    Y[n] = X[n] * aion_inv(n);
  }

  ydot_nuc[ihe4] =
      -k_C12_He4_to_O16_reaclib*Y[ic12]*Y[ihe4]*rho +
      -0.5*k_He4_He4_He4_to_C12_reaclib*Kokkos::pow(Y[ihe4], 3)*Kokkos::pow(rho, 2);

  ydot_nuc[ic12] =
      -k_C12_He4_to_O16_reaclib*Y[ic12]*Y[ihe4]*rho +
      0.16666666666666667*k_He4_He4_He4_to_C12_reaclib*Kokkos::pow(Y[ihe4], 3)*Kokkos::pow(rho, 2);

  ydot_nuc[io16] =
      k_C12_He4_to_O16_reaclib*Y[ic12]*Y[ihe4]*rho;

  ydot_nuc_dt[ihe4] =
      -k_C12_He4_to_O16_reaclib_dt*Y[ic12]*Y[ihe4]*rho +
      -0.5*k_He4_He4_He4_to_C12_reaclib_dt*Kokkos::pow(Y[ihe4], 3)*Kokkos::pow(rho, 2);

  ydot_nuc_dt[ic12] =
      -k_C12_He4_to_O16_reaclib_dt*Y[ic12]*Y[ihe4]*rho +
      0.16666666666666667*k_He4_He4_He4_to_C12_reaclib_dt*Kokkos::pow(Y[ihe4], 3)*Kokkos::pow(rho, 2);

  ydot_nuc_dt[io16] =
      k_C12_He4_to_O16_reaclib_dt*Y[ic12]*Y[ihe4]*rho;
}
"""

JAC_REFERENCE = """
void PopulateJac(Real rho, Real temp, Real X[], Real cv, Real ex[], Real J[][NSPECIES]) {

  tf_t tfactors = evaluate_tfactors(temp);

  Real k_C12_He4_to_O16_reaclib = 0.0;
  Real k_C12_He4_to_O16_reaclib_dt = 0.0;

  Real k_He4_He4_He4_to_C12_reaclib = 0.0;
  Real k_He4_He4_He4_to_C12_reaclib_dt = 0.0;

  rate_C12_He4_to_O16_reaclib(tfactors, k_C12_He4_to_O16_reaclib, k_C12_He4_to_O16_reaclib_dt);
  rate_He4_He4_He4_to_C12_reaclib(tfactors, k_He4_He4_He4_to_C12_reaclib, k_He4_He4_He4_to_C12_reaclib_dt);

  Real ydot_nuc[NSPECIES];
  Real ydot_nuc_dt[NSPECIES];
  Real scratch;

  Real Y[NSPECIES];

  for (int n=0; n<NSPECIES; n++) {
    Y[n] = X[n] * aion_inv(n);
  }

  rhs_nuc(rho, temp, X, ydot_nuc, ydot_nuc_dt);

  scratch = -k_C12_He4_to_O16_reaclib*Y[ic12]*rho - 1.5*k_He4_He4_He4_to_C12_reaclib*Kokkos::pow(Y[ihe4], 2)*Kokkos::pow(rho, 2);
  J[ihe4][ihe4] = scratch;

  scratch = -k_C12_He4_to_O16_reaclib*Y[ihe4]*rho;
  J[ihe4][ic12] = scratch;

  scratch = 0.0;
  J[ihe4][io16] = scratch;

  scratch = -k_C12_He4_to_O16_reaclib*Y[ic12]*rho + 0.5*k_He4_He4_He4_to_C12_reaclib*Kokkos::pow(Y[ihe4], 2)*Kokkos::pow(rho, 2);
  J[ic12][ihe4] = scratch;

  scratch = -k_C12_He4_to_O16_reaclib*Y[ihe4]*rho;
  J[ic12][ic12] = scratch;

  scratch = 0.0;
  J[ic12][io16] = scratch;

  scratch = k_C12_He4_to_O16_reaclib*Y[ic12]*rho;
  J[io16][ihe4] = scratch;

  scratch = k_C12_He4_to_O16_reaclib*Y[ihe4]*rho;
  J[io16][ic12] = scratch;

  scratch = 0.0;
  J[io16][io16] = scratch;

  //Add the weights:
  for(int m=0; m<NSPECIES; m++) {
    for(int n=0; n<NSPECIES; n++) {
      J[m][n] *= aion(m) * aion_inv(n);
    }
  }

  //Add the EOS correction: at fixed eps, dT/dX_n = -ex[n]/cv, so the rates' temperature
  //dependence enters every column through dXdot_m/dT = aion(m)*ydot_nuc_dt[m]
  for(int m=0; m<NSPECIES; m++) {
    for(int n=0; n<NSPECIES; n++) {
      J[m][n] -= aion(m)*ydot_nuc_dt[m]*ex[n] / cv;
    }
  }
}
"""


def normalize(text):
    """Remove blank lines and differences in the amount of whitespace."""
    return [" ".join(line.split()) for line in text.splitlines() if line.strip()]


def get_function(text, name):
    """Extract a void function from the generated header."""
    start = text.index(f"void {name}(")
    return text[start:text.index("\n}\n", start) + 2]


def evaluate(expr, variables):
    """Evaluate a generated C++ expression using python."""
    expr = re.sub(r"Y\[(\w+)\]", r"Y['\1']", expr.replace("Kokkos::pow", "pow"))
    return eval(f"({expr})", {"pow": pow}, variables)  # pylint: disable=eval-used


class TestAthenaKNetwork:
    @pytest.fixture(scope="class")
    @classmethod
    def fn(cls, reaclib_library):
        lib = reaclib_library.linking_nuclei(["he4", "c12", "o16"], with_reverse=False)
        return networks.AthenaKNetwork(libraries=[lib])

    def test_reaclib_rate_functions(self, fn):
        output = io.StringIO()
        fn._reaclib_rate_functions(0, output)  # pylint: disable=protected-access
        assert normalize(output.getvalue()) == normalize(REFERENCE)

    def test_write_network(self, fn, tmp_path):
        fn.write_network(odir=tmp_path)
        output = (tmp_path / "athenak-cxx-network.hpp").read_text(encoding="utf-8")
        # every template tag should have been replaced
        assert not re.search(r"<\w+>\(\d+\)", output)
        assert "\n".join(normalize(REFERENCE)) in "\n".join(normalize(output))

    @pytest.mark.parametrize("name, reference", [("rhs_nuc", RHS_REFERENCE),
                                                 ("PopulateJac", JAC_REFERENCE)])
    def test_rhs_and_jacobian(self, fn, tmp_path, name, reference):
        fn.write_network(odir=tmp_path)
        output = (tmp_path / "athenak-cxx-network.hpp").read_text(encoding="utf-8")
        # line breaks may differ, so compare the whitespace-separated pieces
        assert get_function(output, name).split() == reference.split()

    def test_values_with_reverse_rates(self, reaclib_library, tmp_path):
        """Compare the generated expressions to the python evaluation."""
        lib = reaclib_library.linking_nuclei(["p", "n", "he4", "c12", "n13", "o16"])
        net = networks.AthenaKNetwork(libraries=[lib])
        net.write_network(odir=tmp_path)
        output = (tmp_path / "athenak-cxx-network.hpp").read_text(encoding="utf-8")

        comp = Composition(net.unique_nuclei)
        comp.set_equal()
        state = ThermoState(rho=1.e6, T=2.e9, comp=comp)

        nuclei = {f"i{n.short_spec_name}": n for n in net.unique_nuclei}
        molar = comp.get_molar()
        variables = {"rho": state.rho, "Y": {k: molar[n] for k, n in nuclei.items()}}
        variables |= {f"k_{r.fname}": r.eval(state.T) for r in net.reaclib_rates}

        ydots = re.findall(r"^  ydot_nuc\[(\w+)\] =(.*?);", get_function(output, "rhs_nuc"),
                           re.DOTALL | re.MULTILINE)
        assert [name for name, _ in ydots] == list(nuclei)
        ydots_ref = net.evaluate_ydots(state)
        for name, expr in ydots:
            assert evaluate(expr, variables) == pytest.approx(ydots_ref[nuclei[name]], rel=1.e-12, abs=0)

        jac = re.findall(r"scratch = (.*?);\s+J\[(\w+)\]\[(\w+)\] = scratch;",
                         get_function(output, "PopulateJac"), re.DOTALL)
        assert [(row, col) for _, row, col in jac] == [(m, n) for m in nuclei for n in nuclei]
        jac_ref = net.evaluate_jacobian(state).flatten()
        for (expr, _, _), ref in zip(jac, jac_ref):
            assert evaluate(expr, variables) == pytest.approx(ref, rel=1.e-12, abs=0)

    @pytest.mark.parametrize("nuclei", [["he4", "c12"], ["he4", "c12", "o16"]])
    @pytest.mark.parametrize("func", ["_fill_inuc", "_fill_aion", "_fill_aion_inv", "_fill_dm",
                                      "_fill_zion", "_fill_spec_names", "_fill_mion"])
    def test_species_commas(self, reaclib_library, nuclei, func):
        lib = reaclib_library.linking_nuclei(nuclei, with_reverse=False)
        net = networks.AthenaKNetwork(libraries=[lib])
        output = io.StringIO()
        getattr(net, func)(1, output)
        entries = [line.split("//")[0].strip() for line in output.getvalue().splitlines()]
        assert len(entries) == len(nuclei)
        assert all(e.endswith(",") for e in entries[:-1])
        assert not entries[-1].endswith(",")
