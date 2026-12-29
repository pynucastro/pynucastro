# test the comparison of the BetaLimitedRate on a beta-limited
# CNO cycle

import sys
import warnings
from pathlib import Path

import pytest
from pytest import approx

from pynucastro.networks.network_compare import NetworkCompare
from pynucastro.nucdata.nucleus import Nucleus
from pynucastro.rates.beta_limited_rate import BetaLimitedRate
from pynucastro.rates.branched_rate import BranchedRate
from pynucastro.rates.library import Library
from pynucastro.rates.modified_rate import ModifiedRate


def _skip_build():
    return sys.platform == "darwin" or sys.platform.startswith("win")


class TestNetworkCompare:

    # pylint: disable=duplicate-code
    @pytest.fixture(scope="class")
    @classmethod
    def lib(cls, reaclib_library):

        rn14pg = reaclib_library.get_rate_by_name("n14(p,g)o15")
        ro15betap = reaclib_library.get_rate_by_name("o15(,)n15")
        ro14betap = reaclib_library.get_rate_by_name("o14(,)n14")

        rn14pg_betalim = BetaLimitedRate(rn14pg,
                                         [ro15betap, ro14betap],
                                         limiter_nucleus="p",
                                         description="N14(p,g)O15 limited by O14(β+) and O15(β+)")

        rc12pg = reaclib_library.get_rate_by_name("c12(p,g)n13")
        rn15pa = reaclib_library.get_rate_by_name("n15(p,a)c12")
        rn15pg = reaclib_library.get_rate_by_name("n15(p,g)o16")
        ro16pg = reaclib_library.get_rate_by_name("o16(p,g)f17")
        rf17betap = reaclib_library.get_rate_by_name("f17(,)o17")

        rc12_2p_n14 = ModifiedRate(rc12pg,
                                   new_products=[Nucleus("n14")],
                                   stoichiometry={Nucleus("p"): 2},
                                   description="C12(p,g)N13(,e+nu)C13(p,g)N14")

        rn14_2p_c12 = BranchedRate(rn14pg_betalim,
                                   primary_branch=rn15pa,
                                   other_branch=rn15pg,
                                   stoichiometry={Nucleus("p"): 2},
                                   description="N14(p,g)O15(,e+nu)N15(p,a)C12")

        rn14_2p_o16 = BranchedRate(rn14pg_betalim,
                                   primary_branch=rn15pg,
                                   other_branch=rn15pa,
                                   stoichiometry={Nucleus("p"): 2},
                                   description="N14(p,g)O15(,e+nu)N15(p,g)O16")

        ro16pg_betalim = BetaLimitedRate(ro16pg,
                                         [rf17betap],
                                         limiter_nucleus="p",
                                         description="O16(p,g)F17 limited by F17(β+)")

        ro16_2p_n14_a = ModifiedRate(ro16pg_betalim,
                                     new_products=[Nucleus("n14"),
                                                   Nucleus("he4")],
                                     stoichiometry={Nucleus("p"): 2},
                                     description="O16(p,g)F15(e+nu)O17(p,a)N14")

        lib = Library(rates=[rc12_2p_n14, rn14_2p_c12, rn14_2p_o16, ro16_2p_n14_a])
        return lib

    @pytest.fixture(scope="class")
    @classmethod
    def nc(cls, lib):
        cxx_test_path = Path("_test_compare_beta_limited_cxx/")
        amrex_test_path = Path("_test_compare_beta_limited_amrex/")

        nc = NetworkCompare(lib,
                            include_amrex=True,
                            include_simple_cxx=True,
                            python_module_name="beta_limited_compare.py",
                            amrex_test_path=amrex_test_path,
                            cxx_test_path=cxx_test_path)
        return nc

    @pytest.fixture(scope="class")
    @classmethod
    def eval_cond1(cls, nc):
        # thermodynamic conditions -- this should be beta-limited
        rho = 200
        T = 2.e8

        if not _skip_build():
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", category=UserWarning)
                nc.evaluate(rho=rho, T=T)

        return nc

    @pytest.mark.skipif(_skip_build(),
                        reason="We do not build C++ on Mac or Windows")
    def test_compare_ydots(self, eval_cond1):

        # compare the AMReX, and python module nets to the
        # python inline version

        for other in [eval_cond1.ydots_cxx, eval_cond1.ydots_amrex, eval_cond1.ydots_py_module]:
            for nuc in eval_cond1.ydots_py_inline:
                assert other[nuc] == approx(eval_cond1.ydots_py_inline[nuc],
                                            rel=1.e-11, abs=1.e-30)

    @pytest.mark.skipif(_skip_build(),
                        reason="We do not build C++ on Mac or Windows")
    def test_compare_jac(self, eval_cond1):

        eval_cond1.compare_results(quantity="jac",
                                   rtol=1.e-11, atol=1.e-80)

    @pytest.mark.skipif(_skip_build(),
                        reason="We do not build C++ on Mac or Windows")
    def test_compare_rates(self, eval_cond1):

        # compare the AMReX, and python module nets to the
        # python inline version

        for other in [eval_cond1.rates_cxx, eval_cond1.rates_amrex, eval_cond1.rates_py_module]:
            for nuc in eval_cond1.rates_py_inline:
                assert other[nuc] == approx(eval_cond1.rates_py_inline[nuc],
                                            rel=1.e-11, abs=1.e-30)

    @pytest.mark.skipif(_skip_build(),
                        reason="We do not build C++ on Mac or Windows")
    def test_compare_energy(self, eval_cond1):

        for other in [eval_cond1.enuc_cxx, eval_cond1.enuc_amrex, eval_cond1.enuc_py_module]:
            assert other == approx(eval_cond1.enuc_py_inline,
                                   rel=1.e-10, abs=1.e-30)
        for other in [eval_cond1.enu_weak_cxx, eval_cond1.enu_weak_amrex, eval_cond1.enu_weak_py_module]:
            assert other == approx(eval_cond1.enu_weak_py_inline,
                                   rel=1.e-10, abs=1.e-30)

    # pylint: enable=duplicate-code
