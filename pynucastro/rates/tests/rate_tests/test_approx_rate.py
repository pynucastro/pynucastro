# unit tests for approximate rates

import pytest
from pytest import approx

import pynucastro as pyna
from pynucastro.rates import make_CO_approx_rates, make_double_neutron_rates


class TestAlphaGammaTfactors:
    @pytest.fixture(scope="class")
    @classmethod
    def rc(cls, reaclib_library):
        mylib = reaclib_library.linking_nuclei(["mg24", "al27", "si28", "he4", "p"])
        return pyna.RateCollection(libraries=[mylib])

    @pytest.fixture(scope="class")
    @classmethod
    def rp(cls, rc):
        return rc.get_rate("mg24_he4_to_si28")

    @pytest.fixture(scope="class")
    @classmethod
    def rs(cls, rc):
        return [rc.get_rate("mg24_he4_to_p_al27"), rc.get_rate("al27_p_to_si28")]

    @pytest.fixture(scope="class")
    @classmethod
    def ar(cls, rc, rp, rs):
        # approximate Mg24(a,g)Si28 together with Mg24(a,p)Al27(p,g)Si28
        rates = {"A(a,g)B": rp,
                 "A(a,p)X": rs[0],
                 "X(p,g)B": rs[1],
                 "B(g,a)A": rc.get_rate("si28_to_he4_mg24"),
                 "B(g,p)X": rc.get_rate("si28_to_p_al27"),
                 "X(p,a)A": rc.get_rate("al27_p_to_he4_mg24")}

        return pyna.ApproximateRate(rates)

    def test_label(self, ar):
        assert ar.fname == "Mg24_He4_to_Si28_approx"

    def test_low_temp(self, ar, rp, rs):
        # at low temperatures, the approximate (a,g) should be ~ (a,g) + (a,p)

        T = 5.e8
        assert ar.eval(T) == approx(rp.eval(T) + rs[0].eval(T), 1.e-6)

        T = 1.e9
        assert ar.eval(T) == approx(rp.eval(T) + rs[0].eval(T), 0.1)

    def test_child_rates(self, ar):

        cr = ar.get_child_rates()
        assert cr[0].fname == "Mg24_He4_to_p_Al27_reaclib"
        assert cr[1].fname == "Mg24_He4_to_Si28_reaclib"
        assert cr[2].fname == "Al27_p_to_He4_Mg24_reaclib"
        assert cr[3].fname == "Al27_p_to_Si28_reaclib"
        assert cr[4].fname == "Si28_to_He4_Mg24_reaclib"
        assert cr[5].fname == "Si28_to_p_Al27_reaclib"

        assert len(cr) == 6


class TestDoubleN:

    @pytest.fixture(scope="class")
    @classmethod
    def nn(cls, reaclib_library):
        return make_double_neutron_rates(reaclib_library, "Fe52", "Fe54")

    def test_nn_name(self, nn):
        """ this is run before each test """

        rf, rr = nn

        assert rf.fname == "Fe52_n_n_to_Fe54_approx"
        assert rr.fname == "Fe54_to_Fe52_n_n_approx"

    def test_Q(self, nn):

        rf, _ = nn

        assert rf.Q == approx(24.064516141999405)

    def test_func(self, nn):

        rf, _ = nn

        assert rf.function_string_py() == \
"""@numba.njit()
def Fe52_n_n_to_Fe54_approx(rate_eval, rho=None, Y=None):
    Yn = Y[jn]
    r2_ng = rate_eval.rates[RateIdx.Fe53_n_to_Fe54_reaclib]
    r1_gn = rate_eval.rates[RateIdx.Fe53_to_n_Fe52_reaclib]
    dd = 1.0 / (rho * Yn * r2_ng + r1_gn)

    r1_ng = rate_eval.rates[RateIdx.Fe52_n_to_Fe53_reaclib]
    rate = 2.0 * r1_ng * r2_ng * dd
    drate_dYN = -rate * dd * rho * r2_ng
    rate_eval.rates[RateIdx.Fe52_n_n_to_Fe54_approx] = rate
    rate_eval.drate_Fe52_n_n_to_Fe54_approx_dYN = drate_dYN

"""

    def test_eval(self, nn):

        rf, rr = nn

        comp = pyna.Composition(["n", "fe52", "fe54"])
        comp.set_equal()

        T = 1.e9
        rho = 2.e7

        rf1, _, __, ___ = rr.hidden_rates

        assert rf1.eval(T, rho=rho, comp=comp) == approx(6511141.861787519)

        Yn = comp.get_molar()[pyna.Nucleus("n")]

        # at low temperature, the reverse rate is ~ zero,
        # so the total rate will just be the first forward
        # rate scaled by rho Y(n)

        assert rf.eval(T, rho=rho, comp=comp) == approx(2.0 * rf1.eval(T, rho=rho, comp=comp) / rho / Yn)


def test_co_approx_accepts_rate_list(reaclib_library):
    """A list returned by ``Library.get_rates()`` is valid input."""

    crates = make_CO_approx_rates(reaclib_library.get_rates(), "C")

    assert len(crates) == 6
