# Tests for BlendedRate inside RateCollection, PythonNetwork, SimpleCxxNetwork,
# and AmrexAstroCxxNetwork (including C++ analytic derivatives vs finite diffs).

import importlib.util
import io
import subprocess
import sys
import warnings
from contextlib import redirect_stdout

import numpy as np
import pytest
from pytest import approx

from pynucastro.networks import (AmrexAstroCxxNetwork, NetworkCompare,
                                 PythonNetwork, RateCollection,
                                 SimpleCxxNetwork)
from pynucastro.nucdata import Composition, Nucleus
from pynucastro.rates import (BlendedRate, Library, ReacLibRate, SingleSet,
                              TabularWeakLibrary, ThermoState)


def _skip_cxx_build():
    return sys.platform == "darwin" or sys.platform.startswith("win")


def _load_python_module(path, name="blended_py_net"):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _make_blended_library(reaclib_library):
    """Build a compact network with both Z < 26 and Z >= 26 BlendedRates."""
    tlib = TabularWeakLibrary(ordering=["ffn", "langanke", "oda"])
    rates = []

    for parent, daughter in [
        ("f20", "ne20"),      # Z = 9 (< 26), beta_neg
        ("na22", "ne22"),     # Z = 11 (< 26), ec / beta_pos
        ("ni56", "co56"),     # Z = 28 (>= 26), ec / beta_pos
        ("co56", "fe56"),     # Z = 27 (>= 26), ec / beta_pos
    ]:
        tab = tlib.get_rate_by_nuclei([Nucleus(parent)], [Nucleus(daughter)])
        low = reaclib_library.get_rate_by_nuclei([Nucleus(parent)], [Nucleus(daughter)])
        rates.append(BlendedRate(tab, low))

    # Add a couple of strong rates so the network is a realistic mixed network
    rates.append(reaclib_library.get_rate_by_name("ne20(a,g)mg24"))
    rates.append(reaclib_library.get_rate_by_name("mg24(g,a)ne20"))

    return Library(rates=rates)


class TestBlendedNetwork:

    @pytest.fixture(scope="class")
    @classmethod
    def blended_lib(cls, reaclib_library):
        return _make_blended_library(reaclib_library)

    def test_collection_classification_and_summary(self, blended_lib):
        rc = RateCollection(libraries=[blended_lib])

        assert len(rc.blended_rates) == 4
        assert len(rc.tabular_rates) == 4
        assert len(rc.rates) == 6
        assert len(rc.get_hidden_rates()) == 8
        assert len(rc.all_rates) == 14

        for br in rc.blended_rates:
            assert not br.removed
            for cr in br.get_child_rates():
                assert cr.removed

        buf = io.StringIO()
        with redirect_stdout(buf):
            rc.summary()
        summary_text = buf.getvalue()
        assert "blended rates: 4" in summary_text
        assert "weak tabular rates: 4" in summary_text
        assert "hidden rates: 8" in summary_text

    @pytest.mark.parametrize("T", [5.0e6, 1.5e7, 4.0e7, 6.8e7, 2.0e8])
    def test_finite_difference_jacobian_all_regimes(self, blended_lib, tmp_path, T):
        net = PythonNetwork(libraries=[blended_lib])
        mod_path = tmp_path / "net_fd.py"
        net.write_network(mod_path)
        mod = _load_python_module(mod_path, name=f"blended_fd_{int(T)}")

        # Off-grid rho*Ye avoids straddling bilinear table grid knots during FD
        rho = 1.5e7
        comp = Composition(net.unique_nuclei, init="uniform")
        Y0 = comp.get_molar_array()
        state = ThermoState(rho=rho, T=T, comp=comp)

        jac_rc = net.evaluate_jacobian(state)
        jac_py = mod.jacobian(0.0, Y0, rho, T)

        assert jac_py == approx(jac_rc, rel=1.0e-12, abs=1.0e-25)

        # Compare against central finite differences of rhs()
        nnuc = len(net.unique_nuclei)
        jac_fd = np.zeros((nnuc, nnuc), dtype=np.float64)
        eps = 1.0e-6
        for j in range(nnuc):
            dY = eps * Y0[j]
            Y_hi = Y0.copy()
            Y_lo = Y0.copy()
            Y_hi[j] += dY
            Y_lo[j] -= dY
            f_hi = mod.rhs(0.0, Y_hi, rho, T)
            f_lo = mod.rhs(0.0, Y_lo, rho, T)
            jac_fd[:, j] = (f_hi - f_lo) / (2.0 * dY)

        assert jac_py == approx(jac_fd, rel=1.0e-5, abs=1.0e-22)

    def test_compare_inline_python_and_simple_cxx_all_regimes(self, blended_lib, tmp_path):
        cxx_path = tmp_path / "simple_cxx_blended"
        py_path = tmp_path / "compare_blended_py.py"

        nc = NetworkCompare(
            blended_lib,
            use_screening=False,
            include_amrex=False,
            include_simple_cxx=not _skip_cxx_build(),
            python_module_name=str(py_path),
            cxx_test_path=cxx_path,
        )

        # Temperatures covering every combination of Z<26 and Z>=26 regimes:
        # 5e6:  both pure low-T
        # 1.5e7: Z<26 blended, Z>=26 pure low-T
        # 4.0e7: Z<26 pure tabular, Z>=26 pure low-T
        # 6.8e7: Z<26 pure tabular, Z>=26 blended
        # 2.0e8: both pure tabular
        rho = 1.5e7
        for T in (5.0e6, 1.5e7, 4.0e7, 6.8e7, 2.0e8):
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", category=UserWarning)
                nc.evaluate(rho=rho, T=T)

            nc.compare_results(quantity="ydots", rtol=1.0e-11, atol=1.0e-30)
            nc.compare_results(quantity="rates", rtol=1.0e-11, atol=1.0e-30)
            nc.compare_results(quantity="jac", rtol=1.0e-11, atol=1.0e-30)
            nc.compare_results(quantity="enu_weak", rtol=1.0e-10, atol=1.0e-30)
            # Total nuclear energy generation including weak neutrino losses:
            # py_inline already includes enu_weak, while py_module / cxx store
            # mass-difference energy and enu_weak separately.
            assert (nc.enuc_py_module + nc.enu_weak_py_module) == approx(
                nc.enuc_py_inline, rel=1.0e-10, abs=1.0e-30
            )
            if nc.enuc_cxx is not None:
                assert (nc.enuc_cxx + nc.enu_weak_cxx) == approx(
                    nc.enuc_py_inline, rel=1.0e-10, abs=1.0e-30
                )

    def test_suzuki_gamma_heating_py_vs_cxx(self, reaclib_library, tmp_path):
        """Verify Suzuki tabular weak rate (with gamma heating) matches
        between generated PythonNetwork and SimpleCxxNetwork in all regimes.
        """
        tlib = TabularWeakLibrary()
        tab = tlib.get_rate_by_nuclei([Nucleus("f20")], [Nucleus("ne20")])
        low = reaclib_library.get_rate_by_nuclei([Nucleus("f20")], [Nucleus("ne20")])
        br = BlendedRate(tab, low)
        lib = Library(rates=[br])

        cxx_path = tmp_path / "simple_cxx_suzuki"
        py_path = tmp_path / "compare_suzuki_py.py"
        nc = NetworkCompare(
            lib,
            use_screening=False,
            include_amrex=False,
            include_simple_cxx=not _skip_cxx_build(),
            python_module_name=str(py_path),
            cxx_test_path=cxx_path,
        )

        rho = 1.5e7
        for T in (5.0e6, 1.5e7, 5.0e7):
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", category=UserWarning)
                nc.evaluate(rho=rho, T=T)

            nc.compare_results(quantity="ydots", rtol=1.0e-11, atol=1.0e-30)
            nc.compare_results(quantity="rates", rtol=1.0e-11, atol=1.0e-30)
            nc.compare_results(quantity="jac", rtol=1.0e-11, atol=1.0e-30)
            if nc.enu_weak_cxx is not None:
                assert nc.enu_weak_cxx == approx(
                    nc.enu_weak_py_module, rel=1.0e-10, abs=1.0e-30
                )
                assert nc.enuc_cxx == approx(
                    nc.enuc_py_module, rel=1.0e-10, abs=1.0e-30
                )

    def test_ye_weighted_low_t_network_comparison(self, tmp_path):
        tlib = TabularWeakLibrary(ordering=["ffn", "langanke", "oda"])
        tab = tlib.get_rate_by_nuclei([Nucleus("na22")], [Nucleus("ne22")])

        ss = SingleSet([-18.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0],
                       labelprops="testw ")
        low_ec = ReacLibRate(
            reactants=[Nucleus("na22")],
            products=[Nucleus("ne22")],
            sets=[ss],
            weak_type="electron_capture",
            label="testec",
        )
        br = BlendedRate(tab, low_ec)
        lib = Library(rates=[br])

        cxx_path = tmp_path / "simple_cxx_ye"
        py_path = tmp_path / "compare_ye_py.py"
        nc = NetworkCompare(
            lib,
            use_screening=False,
            include_amrex=False,
            include_simple_cxx=not _skip_cxx_build(),
            python_module_name=str(py_path),
            cxx_test_path=cxx_path,
        )

        rho = 5.0e6
        for T in (5.0e6, 1.4e7, 5.0e7):
            nc.evaluate(rho=rho, T=T)
            nc.compare_results(quantity="ydots", rtol=1.0e-11, atol=1.0e-30)
            nc.compare_results(quantity="rates", rtol=1.0e-11, atol=1.0e-30)
            nc.compare_results(quantity="jac", rtol=1.0e-11, atol=1.0e-30)
            nc.compare_results(quantity="enu_weak", rtol=1.0e-10, atol=1.0e-30)
            assert (nc.enuc_py_module + nc.enu_weak_py_module) == approx(
                nc.enuc_py_inline, rel=1.0e-10, abs=1.0e-30
            )
            if nc.enuc_cxx is not None:
                assert (nc.enuc_cxx + nc.enu_weak_cxx) == approx(
                    nc.enuc_py_inline, rel=1.0e-10, abs=1.0e-30
                )

    @pytest.mark.skipif(_skip_cxx_build(),
                        reason="We do not build C++ on Mac or Windows")
    def test_cxx_analytic_derivatives_vs_finite_difference(self, reaclib_library, tmp_path):
        """Compile SimpleCxxNetwork with -Wall -Wextra -Werror and verify
        dscreened_rates_dT, dweak_ydot_dYe, denuc_weak_dY, denuc_weak_dT,
        and denuc_weak_dYe against central finite differences in all 3 regimes.
        """
        tlib = TabularWeakLibrary(ordering=["ffn", "langanke", "oda"])
        tab_f20 = tlib.get_rate_by_nuclei([Nucleus("f20")], [Nucleus("ne20")])
        low_f20 = reaclib_library.get_rate_by_nuclei([Nucleus("f20")], [Nucleus("ne20")])
        br_f20 = BlendedRate(tab_f20, low_f20)

        tab_na22 = tlib.get_rate_by_nuclei([Nucleus("na22")], [Nucleus("ne22")])
        ss = SingleSet([-18.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0],
                       labelprops="testw ")
        low_na22_ec = ReacLibRate(
            reactants=[Nucleus("na22")],
            products=[Nucleus("ne22")],
            sets=[ss],
            weak_type="electron_capture",
            label="testec",
        )
        br_na22 = BlendedRate(tab_na22, low_na22_ec)

        net = SimpleCxxNetwork(rates=[br_f20, br_na22])
        net_dir = tmp_path / "cxx_derivs"
        net.write_network(odir=net_dir)

        driver = net_dir / "check_derivs.cpp"
        driver.write_text(f"""\
#include <cmath>
#include <iostream>
#include <cstdlib>

#include <actual_network.H>
#include <actual_rhs.H>

static bool close_enough(double a, double b, double rtol = 1.e-5, double atol = 1.e-20) {{
    return std::abs(a - b) <= atol + rtol * std::max(std::abs(a), std::abs(b));
}}

int main() {{
    const double rho = 1.5e7;
    const double temps[] = {{5.0e6, 1.4e7, 1.25e9}};
    const double eps = 1.0e-6;

    Array1D<Real, 1, NumSpec> Y;
    for (int i = 1; i <= NumSpec; ++i) {{
        Y(i) = (1.0 / NumSpec) * aion_inv[i-1];
    }}

    double ye0 = 0.0;
    for (int i = 1; i <= NumSpec; ++i) {{
        ye0 += Y(i) * zion[i-1];
    }}

    for (double T : temps) {{
        const double rhoy = rho * ye0;
        const tf_t tf = evaluate_tfactors(T);
        rate_derivs_t rd{{}};
        rate_util::fill_rates(tf, T, rho, rhoy, Y, rd);

        // Temperature finite differences
        const double dT = eps * T;
        rate_t r_Thi{{}}, r_Tlo{{}};
        rate_util::fill_rates(evaluate_tfactors(T + dT), T + dT, rho, rhoy, Y, r_Thi);
        rate_util::fill_rates(evaluate_tfactors(T - dT), T - dT, rho, rhoy, Y, r_Tlo);

        for (int k : {{static_cast<int>(Rates::k_{br_f20.fname}),
                       static_cast<int>(Rates::k_{br_na22.fname})}}) {{
            const double fd = (r_Thi.screened_rates(k) - r_Tlo.screened_rates(k)) / (2.0 * dT);
            const double an = rd.dscreened_rates_dT(k);
            if (!close_enough(an, fd)) {{
                std::cerr << "FAIL dscreened_rates_dT k=" << k << " T=" << T
                          << " an=" << an << " fd=" << fd << "\\n";
                return 1;
            }}
        }}

        const double denuc_dT_fd = (r_Thi.enuc_weak - r_Tlo.enuc_weak) / (2.0 * dT);
        if (!close_enough(rd.denuc_weak_dT, denuc_dT_fd)) {{
            std::cerr << "FAIL denuc_weak_dT T=" << T
                      << " an=" << rd.denuc_weak_dT << " fd=" << denuc_dT_fd << "\\n";
            return 1;
        }}

        // Ye finite differences (holding Y fixed, perturbing rhoy = rho * ye)
        const double dye = eps * ye0;
        rate_t r_yehi{{}}, r_yelo{{}};
        rate_util::fill_rates(tf, T, rho, rho * (ye0 + dye), Y, r_yehi);
        rate_util::fill_rates(tf, T, rho, rho * (ye0 - dye), Y, r_yelo);

        const double denuc_dYe_fd = (r_yehi.enuc_weak - r_yelo.enuc_weak) / (2.0 * dye);
        if (!close_enough(rd.denuc_weak_dYe, denuc_dYe_fd)) {{
            std::cerr << "FAIL denuc_weak_dYe T=" << T
                      << " an=" << rd.denuc_weak_dYe << " fd=" << denuc_dYe_fd << "\\n";
            return 1;
        }}

        burn_t st_dummy{{}};
        st_dummy.rho = rho;
        st_dummy.T = T;
        st_dummy.y_e = ye0;
        Array1D<Real, 1, NumSpec> yd_hi{{}}, yd_lo{{}};
        rhs_nuc(st_dummy, yd_hi, Y, r_yehi.screened_rates);
        rhs_nuc(st_dummy, yd_lo, Y, r_yelo.screened_rates);
        for (int i = 1; i <= NumSpec; ++i) {{
            const double dweak_fd = (yd_hi(i) - yd_lo(i)) / (2.0 * dye);
            if (!close_enough(rd.dweak_ydot_dYe(i), dweak_fd)) {{
                std::cerr << "FAIL dweak_ydot_dYe i=" << i << " T=" << T
                          << " an=" << rd.dweak_ydot_dYe(i) << " fd=" << dweak_fd << "\\n";
                return 1;
            }}
        }}

        // Y_i finite differences for denuc_weak_dY (holding rhoy fixed)
        for (int i = 1; i <= NumSpec; ++i) {{
            const double dY = eps * Y(i);
            Array1D<Real, 1, NumSpec> Y_hi = Y;
            Array1D<Real, 1, NumSpec> Y_lo = Y;
            Y_hi(i) += dY;
            Y_lo(i) -= dY;
            rate_t r_Yhi{{}}, r_Ylo{{}};
            rate_util::fill_rates(tf, T, rho, rhoy, Y_hi, r_Yhi);
            rate_util::fill_rates(tf, T, rho, rhoy, Y_lo, r_Ylo);
            const double fd = (r_Yhi.enuc_weak - r_Ylo.enuc_weak) / (2.0 * dY);
            if (!close_enough(rd.denuc_weak_dY(i), fd)) {{
                std::cerr << "FAIL denuc_weak_dY i=" << i << " T=" << T
                          << " an=" << rd.denuc_weak_dY(i) << " fd=" << fd << "\\n";
                return 1;
            }}
        }}
    }}

    return 0;
}}
""")

        exe = net_dir / "check_derivs"
        cmd = [
            "g++", "-std=c++20", "-O2",
            "-Wall", "-Wextra", "-Werror", "-Wno-unused-parameter",
            f"-I{net_dir}",
            str(driver),
            "-o", str(exe),
        ]
        res = subprocess.run(cmd, capture_output=True, text=True, check=False)
        assert res.returncode == 0, f"C++ build failed:\n{res.stderr}"

        run = subprocess.run([str(exe)], capture_output=True, text=True, check=False)
        assert run.returncode == 0, f"Derivative check failed:\n{run.stderr}"

    def test_python_network_integrate_through_blend(self, blended_lib):
        net = PythonNetwork(libraries=[blended_lib])
        comp = Composition(net.unique_nuclei, init="uniform")

        sol = net.integrate_network(
            tmax=1.0e2,
            rho=1.0e6,
            T=1.5e7,
            molar_composition=comp,
            self_heating=False,
        )
        assert sol.success
        assert np.all(np.isfinite(sol.Y))

    def test_amrex_write_network_blended_headers(self, blended_lib, tmp_path):
        net = AmrexAstroCxxNetwork(libraries=[blended_lib])
        out_dir = tmp_path / "amrex_blended"
        net.write_network(odir=out_dir)

        blended_h = (out_dir / "blended_rates.H").read_text()
        actual_rhs_h = (out_dir / "actual_rhs.H").read_text()
        modified_h = (out_dir / "modified_rates.H").read_text()
        make_pkg = (out_dir / "Make.package").read_text()
        fill_rates_h = (out_dir / "fill_rates.H").read_text()
        tabular_h = (out_dir / "tabular_weak_rates.H").read_text()

        assert "#include <blended_rates.H>" in actual_rhs_h
        assert "#include <blended_rates.H>" in modified_h
        assert "using namespace blended_rates;" in modified_h
        assert "CEXE_headers += blended_rates.H" in make_pkg
        assert "namespace blended_rates" in blended_h

        for br in net.blended_rates:
            assert f"void rate_{br.fname}" in blended_h
            assert f"blended_rates::rate_{br.fname}" in fill_rates_h

        # Hidden tabular weak children must not emit standalone enuc_weak accumulation
        assert "rate_eval.enuc_weak +=" not in tabular_h
        assert "rate_eval.enuc_weak +=" in blended_h
