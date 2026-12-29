# Compare BlendedRate networks across Python inline, Python module,
# SimpleCxxNetwork, and AmrexAstroCxxNetwork.

import sys
import warnings
from pathlib import Path

import pytest
from pytest import approx

from pynucastro.networks.network_compare import NetworkCompare
from pynucastro.nucdata import Nucleus
from pynucastro.rates import BlendedRate, Library, TabularWeakLibrary


def _skip_build():
    return sys.platform == "darwin" or sys.platform.startswith("win")


class TestNetworkCompareBlended:

    # pylint: disable=duplicate-code
    @pytest.fixture(scope="class")
    @classmethod
    def lib(cls, reaclib_library):
        tlib = TabularWeakLibrary(ordering=["ffn", "langanke", "oda"])
        rates = []

        for parent, daughter in [
            ("f20", "ne20"),      # Z < 26, beta_neg
            ("na22", "ne22"),     # Z < 26, ec / beta_pos
            ("ni56", "co56"),     # Z >= 26, ec / beta_pos
            ("co56", "fe56"),     # Z >= 26, ec / beta_pos
        ]:
            tab = tlib.get_rate_by_nuclei([Nucleus(parent)], [Nucleus(daughter)])
            low = reaclib_library.get_rate_by_nuclei([Nucleus(parent)], [Nucleus(daughter)])
            rates.append(BlendedRate(tab, low))

        rates.append(reaclib_library.get_rate_by_name("ne20(a,g)mg24"))
        rates.append(reaclib_library.get_rate_by_name("mg24(g,a)ne20"))

        return Library(rates=rates)

    @pytest.fixture(scope="class")
    @classmethod
    def nc(cls, lib):
        cxx_test_path = Path("_test_compare_blended_cxx/")
        amrex_test_path = Path("_test_compare_blended_amrex/")

        return NetworkCompare(
            lib,
            include_amrex=True,
            include_simple_cxx=True,
            python_module_name="blended_compare.py",
            amrex_test_path=amrex_test_path,
            cxx_test_path=cxx_test_path,
        )

    @pytest.mark.skipif(_skip_build(),
                        reason="We do not build C++ on Mac or Windows")
    @pytest.mark.parametrize("T", [1.5e7, 6.8e7, 2.0e8])
    def test_compare_blended_regimes(self, nc, T):
        rho = 1.5e7
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", category=UserWarning)
            nc.evaluate(rho=rho, T=T)

        nc.compare_results(quantity="ydots", rtol=1.0e-11, atol=1.0e-30)
        nc.compare_results(quantity="rates", rtol=1.0e-11, atol=1.0e-30)
        nc.compare_results(quantity="jac", rtol=1.0e-11, atol=1.0e-30)
        nc.compare_results(quantity="enu_weak", rtol=1.0e-10, atol=1.0e-30)
        for enuc_other, enu_other in (
            (nc.enuc_py_module, nc.enu_weak_py_module),
            (nc.enuc_cxx, nc.enu_weak_cxx),
            (nc.enuc_amrex, nc.enu_weak_amrex),
        ):
            assert (enuc_other + enu_other) == approx(
                nc.enuc_py_inline, rel=1.0e-10, abs=1.0e-30
            )

    # pylint: enable=duplicate-code
