# this will create a network using a ModifiedRate.

import copy
import importlib.util
import shutil
import sys
import warnings

import numpy as np
import pytest
from pytest import approx

import pynucastro as pyna
from pynucastro.networks.network_compare import NetworkCompare


class TestModifiedRate:
    @pytest.fixture(scope="class")
    @classmethod
    def new_net(cls, reaclib_library):
        # create a network that uses a ModifiedRate

        lib = reaclib_library.linking_nuclei(["he4", "c12", "o16",
                                              "ne20", "mg24"],
                                             with_reverse=False)

        _c12c12_other = reaclib_library.get_rate_by_name("c12(c12,n)mg23")
        c12c12_other = copy.deepcopy(_c12c12_other)
        c12c12_new = pyna.ModifiedRate(c12c12_other,
                                       new_products=["mg24"])
        lib.add_rate(c12c12_new)

        return pyna.PythonNetwork(libraries=[lib])

    def test_hidden_rates(self, new_net):

        assert len(new_net.get_hidden_rates()) == 1

    def test_all_rates(self, new_net):

        assert len(new_net.all_rates) == 8

    def test_module(self, new_net):
        """write the new network to a file and import it and then
        compare the ydots that the rhs() function gives to the
        evaluate_ydots from the PythonNetwork object"""

        comp = pyna.Composition(new_net.unique_nuclei)
        comp.set_equal()

        rho = 1.e8
        T = 2.e9

        new_net.write_network("test_modified_net.py")
        import test_modified_net as mn  # pylint: disable=import-outside-toplevel,import-error  # noqa: PLC0415

        Y = np.asarray(list(comp.get_molar().values()))

        module_ydots = mn.rhs(0.0, Y, rho, T)

        state = pyna.ThermoState(rho=rho, T=T, comp=comp)
        net_ydots = new_net.evaluate_ydots(state)

        for n, k in enumerate(net_ydots):
            assert net_ydots[k] == approx(module_ydots[n], rel=1.e-11, abs=1.e-14)

    def test_Q_value(self, reaclib_library):
        r = reaclib_library.get_rate_by_name("c12(a,g)o16")
        mr_1 = pyna.ModifiedRate(r, new_reactants=["he4", "c12"],
                                 new_products=["ne20"], stoichiometry={pyna.Nucleus("he4"): 2})
        mr_2 = pyna.ModifiedRate(r, new_reactants=["he4", "he4", "c12"], new_products=["ne20"])

        assert mr_1.Q == mr_2.Q

    def test_electron_capture_codegen_and_rhs(self, reaclib_library, tmp_path):
        """Verify Python and C++ code generation and RHS evaluation for wrapped electron captures."""

        ec_he3 = next(
            r for r in reaclib_library.get_rates()
            if r.weak_type == "electron_capture" and
            [n.raw for n in r.reactants] == ["he3"]
        )
        mod_he3 = pyna.ModifiedRate(ec_he3)

        assert mod_he3.ydot_string_py() == (
            "rho*ye(Y)*Y[jhe3]*rate_eval.rates[RateIdx.He3_to_t_electron_capture_modified]"
        )
        assert mod_he3.jacobian_string_py(pyna.Nucleus("he3")) == (
            "rho*ye(Y)*rate_eval.rates[RateIdx.He3_to_t_electron_capture_modified]"
        )

        _, rpep = reaclib_library.get_rate_by_name("p(p,)d")
        mod_pep = pyna.ModifiedRate(rpep,
                                    new_products=["he3"],
                                    stoichiometry={pyna.Nucleus("p"): 3},
                                    rate_source=rpep.src)
        assert mod_pep.ydot_string_py() == (
            "5.00000000000000e-01*rho**2*ye(Y)*Y[jp]**2*"
            "rate_eval.rates[RateIdx.p_p_p_to_He3_electron_capture_modified]"
        )
        assert mod_pep.jacobian_string_py(pyna.Nucleus("p")) == (
            "5.00000000000000e-01*rho**2*ye(Y)*2*Y[jp]*"
            "rate_eval.rates[RateIdx.p_p_p_to_He3_electron_capture_modified]"
        )

        # Verify generated PythonNetwork RHS and Jacobian match direct evaluation.
        pnet = pyna.PythonNetwork(rates=[mod_he3])
        mod_path = tmp_path / "mod_ec_net.py"
        pnet.write_network(str(mod_path))
        spec = importlib.util.spec_from_file_location("mod_ec_net", mod_path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)

        for rho, x_he3 in ((1.e2, 0.25), (1.e6, 0.5), (1.e9, 0.8)):
            comp = pyna.Composition(pnet.unique_nuclei)
            comp.set_dict({"he3": x_he3, "t": 1.0 - x_he3})
            state = pyna.ThermoState(rho=rho, T=1.e8, comp=comp)
            Y = np.asarray(list(comp.get_molar().values()))

            gen_ydots = module.rhs(0.0, Y, rho, state.T)
            dir_ydots = pnet.evaluate_ydots(state)
            for idx, nuc in enumerate(dir_ydots):
                assert gen_ydots[idx] == approx(dir_ydots[nuc], rel=1.e-12, abs=1.e-30)

            gen_jac = module.jacobian(0.0, Y, rho, state.T)
            dir_jac = pnet.evaluate_jacobian(state)
            assert gen_jac == approx(dir_jac, rel=1.e-12, abs=1.e-30)

        # Verify emitted C++ abundance, density, and Ye factors in SimpleCxx and AMReX-Astro.
        simple_dir = tmp_path / "simple_cxx"
        snet = pyna.SimpleCxxNetwork(rates=[mod_he3, mod_pep])
        snet.write_network(odir=simple_dir)
        simple_rhs = (simple_dir / "actual_rhs.H").read_text()
        assert (
            "screened_rates(k_He3_to_t_electron_capture_modified)*Y(He3)*state.rho*state.y_e"
            in simple_rhs
        )
        assert (
            "screened_rates(k_p_p_p_to_He3_electron_capture_modified)*"
            "std::pow(Y(H1), 2)*std::pow(state.rho, 2)*state.y_e"
            in simple_rhs
        )

        amrex_dir = tmp_path / "amrex_cxx"
        anet = pyna.AmrexAstroCxxNetwork(rates=[mod_he3, mod_pep])
        anet.write_network(odir=amrex_dir)
        amrex_rhs = (amrex_dir / "actual_rhs.H").read_text()
        assert (
            "screened_rates(k_He3_to_t_electron_capture_modified)*Y(He3)*state.rho*state.y_e"
            in amrex_rhs
        )
        assert (
            "screened_rates(k_p_p_p_to_He3_electron_capture_modified)*"
            "amrex::Math::powi<2>(Y(H1))*amrex::Math::powi<2>(state.rho)*state.y_e"
            in amrex_rhs
        )

        # Compare compiled SimpleCxx RHS and Jacobian against direct evaluation where supported.
        if (
            sys.platform != "darwin" and
            not sys.platform.startswith("win") and
            shutil.which("g++") and
            shutil.which("make")
        ):
            nc = NetworkCompare(
                pyna.Library(rates=[mod_he3]),
                include_amrex=False,
                include_simple_cxx=True,
                python_module_name=str(tmp_path / "compare_mod_ec.py"),
                cxx_test_path=tmp_path / "compare_mod_ec_cxx",
            )
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", category=UserWarning)
                nc.evaluate(rho=1.e6, T=1.e8)
            nc.compare_results(quantity="ydots", rtol=1.e-11, atol=1.e-30)
            nc.compare_results(quantity="jac", rtol=1.e-11, atol=1.e-80)
