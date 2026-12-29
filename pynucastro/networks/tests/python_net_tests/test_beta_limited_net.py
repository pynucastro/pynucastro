"""Tests for BetaLimitedRate Jacobians across RateCollection, PythonNetwork,
and C++ network backends (standalone and composed with ModifiedRate / BranchedRate).

"""

import importlib
import math
import shutil
import subprocess
import sys

import numpy as np
import pytest

import pynucastro as pyna
from pynucastro.networks import AmrexAstroCxxNetwork, SimpleCxxNetwork
from pynucastro.nucdata import Composition, Nucleus
from pynucastro.rates import (BetaLimitedRate, BranchedRate, Library,
                              ModifiedRate)


def _make_state(unique_nuclei, rho, temperature, abundances):
    """Build an unnormalized ThermoState from a molar abundance vector Y."""

    comp = Composition(unique_nuclei)
    for nucleus, abundance in zip(unique_nuclei, abundances):
        comp[nucleus] = nucleus.A * abundance
    return pyna.ThermoState(rho=rho, T=temperature, comp=comp)


def _load_python_network(net, path, module_name):
    """Write a PythonNetwork to ``path`` and import it as ``module_name``."""

    net.write_network(path)
    spec = importlib.util.spec_from_file_location(module_name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _build_beta_limited_cno_library(reaclib_library):
    """Build a CNO library mixing standalone, ModifiedRate, and BranchedRate beta-limited rates."""

    rn14pg = reaclib_library.get_rate_by_name("n14(p,g)o15")
    ro15betap = reaclib_library.get_rate_by_name("o15(,)n15")
    ro14betap = reaclib_library.get_rate_by_name("o14(,)n14")
    rc12pg = reaclib_library.get_rate_by_name("c12(p,g)n13")
    rn13betap = reaclib_library.get_rate_by_name("n13(,)c13")
    rn15pa = reaclib_library.get_rate_by_name("n15(p,a)c12")
    rn15pg = reaclib_library.get_rate_by_name("n15(p,g)o16")
    ro16pg = reaclib_library.get_rate_by_name("o16(p,g)f17")
    rf17betap = reaclib_library.get_rate_by_name("f17(,)o17")

    # Standalone BetaLimitedRate
    rc12pg_lim = BetaLimitedRate(rc12pg, [rn13betap], limiter_nucleus="p")

    # BetaLimitedRate wrapped in BranchedRate (with custom stoichiometry)
    rn14pg_lim = BetaLimitedRate(rn14pg, [ro15betap, ro14betap], limiter_nucleus="p")
    rn14_2p_c12 = BranchedRate(rn14pg_lim,
                               primary_branch=rn15pa,
                               other_branch=rn15pg,
                               stoichiometry={Nucleus("p"): 2})
    rn14_2p_o16 = BranchedRate(rn14pg_lim,
                               primary_branch=rn15pg,
                               other_branch=rn15pa,
                               stoichiometry={Nucleus("p"): 2})

    # BetaLimitedRate wrapped in ModifiedRate (with custom products & stoichiometry)
    ro16pg_lim = BetaLimitedRate(ro16pg, [rf17betap], limiter_nucleus="p")
    ro16_2p_n14_a = ModifiedRate(ro16pg_lim,
                                 new_products=[Nucleus("n14"), Nucleus("he4")],
                                 stoichiometry={Nucleus("p"): 2})

    return Library(rates=[rc12pg_lim, rn14_2p_c12, rn14_2p_o16, ro16_2p_n14_a])


def _skip_cxx_build():
    return sys.platform == "darwin" or sys.platform.startswith("win") or shutil.which("g++") is None


@pytest.mark.parametrize("temperature, rho", [(2.e7, 100.0), (5.e8, 100.0)],
                         ids=["uncapped", "beta_limited"])
def test_beta_limited_python_network_jacobian(reaclib_library, tmp_path, temperature, rho):
    """Verify RateCollection and generated PythonNetwork Jacobians match FD in both regimes."""

    lib = _build_beta_limited_cno_library(reaclib_library)
    net = pyna.PythonNetwork(libraries=[lib])
    module = _load_python_network(net, tmp_path / "beta_limited_cno.py", "beta_limited_cno")

    abundances = np.array([0.4 if n.raw == "p" else 0.6 / ((len(net.unique_nuclei) - 1) * n.A)
                           for n in net.unique_nuclei])

    state = _make_state(net.unique_nuclei, rho, temperature, abundances)
    jac_py = module.jacobian(0.0, abundances, rho, temperature)
    jac_rc = net.evaluate_jacobian(state)

    np.testing.assert_allclose(jac_rc, jac_py, rtol=1.e-12, atol=1.e-14)

    for j, abundance in enumerate(abundances):
        step = 1.e-5 * abundance
        plus = abundances.copy()
        minus = abundances.copy()
        plus[j] += step
        minus[j] -= step

        num_py = (module.rhs(0.0, plus, rho, temperature) -
                  module.rhs(0.0, minus, rho, temperature)) / (2.0 * step)
        np.testing.assert_allclose(jac_py[:, j], num_py, rtol=1.e-7, atol=1.e-12)

        ydot_p = net.evaluate_ydots(_make_state(net.unique_nuclei, rho, temperature, plus))
        ydot_m = net.evaluate_ydots(_make_state(net.unique_nuclei, rho, temperature, minus))
        num_rc = np.array([ydot_p[n] - ydot_m[n] for n in net.unique_nuclei]) / (2.0 * step)
        np.testing.assert_allclose(jac_rc[:, j], num_rc, rtol=1.e-7, atol=1.e-12)


def test_beta_limited_zero_limiter_and_threshold_python_network(reaclib_library, tmp_path):
    """Check Y_limiter == 0 and exact threshold switching across RateCollection and PythonNetwork."""

    rn14pg = reaclib_library.get_rate_by_name("n14(p,g)o15")
    ro15betap = reaclib_library.get_rate_by_name("o15(,)n15")
    r_lim = BetaLimitedRate(rn14pg, [ro15betap], limiter_nucleus="p")

    net = pyna.PythonNetwork(rates=[r_lim])
    module = _load_python_network(net, tmp_path / "beta_lim_single.py", "beta_lim_single")

    # 1. Zero limiter abundance: no ZeroDivisionError and matching uncapped Jacobian
    rho = 100.0
    T = 5.e8
    Y_zero = np.array([0.0 if n.raw == "p" else 0.5 / n.A for n in net.unique_nuclei])
    rhs_zero = module.rhs(0.0, Y_zero, rho, T)
    jac_zero_py = module.jacobian(0.0, Y_zero, rho, T)
    jac_zero_rc = net.evaluate_jacobian(_make_state(net.unique_nuclei, rho, T, Y_zero))

    assert np.all(np.isfinite(rhs_zero))
    assert np.all(np.isfinite(jac_zero_py))
    np.testing.assert_allclose(jac_zero_rc, jac_zero_py, rtol=1.e-13, atol=1.e-15)

    # 2. Exact switching threshold: both backends select the capped branch consistently
    T_th = 1.e8
    r0 = rn14pg.eval(T_th)
    lam_beta = ro15betap.eval(T_th)
    Y_p = 0.5
    rho_th = lam_beta / (r0 * Y_p)
    if r0 * (rho_th * Y_p) < lam_beta:
        rho_th = math.nextafter(rho_th, math.inf)

    Y_th = np.array([Y_p if n.raw == "p" else 0.5 / n.A for n in net.unique_nuclei])
    jac_th_py = module.jacobian(0.0, Y_th, rho_th, T_th)
    jac_th_rc = net.evaluate_jacobian(_make_state(net.unique_nuclei, rho_th, T_th, Y_th))

    np.testing.assert_allclose(jac_th_rc, jac_th_py, rtol=1.e-13, atol=1.e-14)
    jp = module.jp
    np.testing.assert_allclose(jac_th_py[:, jp], 0.0, atol=1.e-14)


def test_branched_with_beta_limited_branch_python_network(reaclib_library, tmp_path):
    """Verify BranchedRate with a BetaLimitedRate branch computes df/dY in PythonNetwork."""

    rn14pg = reaclib_library.get_rate_by_name("n14(p,g)o15")
    rn15pa = reaclib_library.get_rate_by_name("n15(p,a)c12")
    rn15pg = reaclib_library.get_rate_by_name("n15(p,g)o16")
    ro15betap = reaclib_library.get_rate_by_name("o15(,)n15")

    rn15pa_lim = BetaLimitedRate(rn15pa, [ro15betap], limiter_nucleus="p")
    br_rate = BranchedRate(rn14pg, primary_branch=rn15pa_lim, other_branch=rn15pg,
                           stoichiometry={Nucleus("p"): 2})

    net = pyna.PythonNetwork(rates=[br_rate])
    module = _load_python_network(net, tmp_path / "branched_lim.py", "branched_lim")

    rho = 200.0
    T = 5.e8
    abundances = np.array([0.4 if n.raw == "p" else 0.6 / ((len(net.unique_nuclei) - 1) * n.A)
                           for n in net.unique_nuclei])

    jac_py = module.jacobian(0.0, abundances, rho, T)
    jac_rc = net.evaluate_jacobian(_make_state(net.unique_nuclei, rho, T, abundances))
    np.testing.assert_allclose(jac_rc, jac_py, rtol=1.e-12, atol=1.e-14)

    for j, abundance in enumerate(abundances):
        step = 1.e-5 * abundance
        plus = abundances.copy()
        minus = abundances.copy()
        plus[j] += step
        minus[j] -= step
        num_py = (module.rhs(0.0, plus, rho, T) -
                  module.rhs(0.0, minus, rho, T)) / (2.0 * step)
        np.testing.assert_allclose(jac_py[:, j], num_py, rtol=1.e-7, atol=1.e-12)


@pytest.mark.skipif(_skip_cxx_build(), reason="C++ g++ compiler test runs on Linux")
def test_beta_limited_cxx_network_jacobian(reaclib_library, tmp_path):
    """Compile and run SimpleCxxNetwork with strict warnings and verify C++ Jacobians."""

    lib = _build_beta_limited_cno_library(reaclib_library)

    # Also include a BranchedRate whose primary_branch is beta-limited
    ro16pg = reaclib_library.get_rate_by_name("o16(p,g)f17")
    ro17pg = reaclib_library.get_rate_by_name("o17(p,g)f18")
    ro17pa = reaclib_library.get_rate_by_name("o17(p,a)n14")
    rf17betap = reaclib_library.get_rate_by_name("f17(,)o17")
    ro17pg_lim = BetaLimitedRate(ro17pg, [rf17betap], limiter_nucleus="p")
    br_branch_lim = BranchedRate(ro16pg, primary_branch=ro17pg_lim, other_branch=ro17pa,
                                 stoichiometry={Nucleus("p"): 2})
    lib.add_rate(br_branch_lim)

    cxx_dir = tmp_path / "simple_cxx"
    cxx_dir.mkdir()
    cxx_net = SimpleCxxNetwork(libraries=[lib])
    cxx_net.write_network(odir=cxx_dir)

    # Also check AmrexAstroCxxNetwork code generation emits the drate_*_dYP symbols
    amrex_dir = tmp_path / "amrex_cxx"
    amrex_dir.mkdir()
    amrex_net = AmrexAstroCxxNetwork(libraries=[lib])
    amrex_net.write_network(odir=amrex_dir)

    rate_type_txt = (amrex_dir / "rate_type.H").read_text()
    actual_rhs_txt = (amrex_dir / "actual_rhs.H").read_text()
    for r in amrex_net.all_rates:
        if r.rate_comp_dependence:
            for nuc in r.rate_comp_dependence:
                field = f"drate_{r.fname}_dY{nuc.cindex()}"
                assert field in rate_type_txt
                if r in amrex_net.rates:
                    assert f"rate_eval.{field}" in actual_rhs_txt

    driver_src = cxx_dir / "driver.cpp"
    driver_src.write_text(
        """#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#ifdef __GLIBC__
#include <cfenv>
#endif

#include <amrex_bridge.H>
#include <network_properties.H>
#include <actual_network.H>
#include <actual_rhs.H>

int main(int argc, char** argv) {
    if (argc < 4) {
        return 2;
    }
#ifdef __GLIBC__
    feenableexcept(FE_DIVBYZERO | FE_INVALID);
#endif
    const double rho = std::atof(argv[1]);
    const double T = std::atof(argv[2]);
    const double Yp = std::atof(argv[3]);

    actual_network_init();

    burn_t state;
    state.rho = rho;
    state.T = T;
    for (int i = 0; i < NumSpec; ++i) {
        if (i == Species::H1 - 1) {
            state.xn[i] = Yp * aion[i];
        } else {
            state.xn[i] = 0.6 / static_cast<double>(NumSpec - 1);
        }
    }
    state.y_e = 0.0;
    for (int i = 0; i < NumSpec; ++i) {
        state.y_e += zion[i] * state.xn[i] / aion[i];
    }

    Array1D<Real, 1, NumSpec> ydot;
    Real enu_weak{};
    actual_rhs(state, ydot, enu_weak);

    MathArray2D<1, NumSpec, 1, NumSpec> jac;
    actual_jac(state, jac);

    std::cout << std::setprecision(17);
    for (int i = 1; i <= NumSpec; ++i) {
        std::cout << "YDOT " << i << " " << ydot(i) << "\\n";
    }
    for (int i = 1; i <= NumSpec; ++i) {
        for (int j = 1; j <= NumSpec; ++j) {
            std::cout << "JAC " << i << " " << j << " " << jac(i, j) << "\\n";
        }
    }
    return 0;
}
"""
    )

    driver_bin = cxx_dir / "driver"
    compile_cmd = [
        "g++", "-std=c++20", "-O2",
        "-Wall", "-Wextra", "-Wno-unused-parameter", "-Werror",
        "-I", str(cxx_dir),
        str(driver_src),
        "-o", str(driver_bin),
    ]
    subprocess.run(compile_cmd, check=True, capture_output=True, text=True)

    n_spec = len(cxx_net.unique_nuclei)
    for rho, T, Yp in [(100.0, 2.e7, 0.4), (100.0, 5.e8, 0.4), (100.0, 5.e8, 0.0)]:
        proc = subprocess.run([str(driver_bin), repr(rho), repr(T), repr(Yp)],
                              check=True, capture_output=True, text=True)
        ydot_cxx = np.zeros(n_spec)
        jac_cxx = np.zeros((n_spec, n_spec))
        for line in proc.stdout.splitlines():
            parts = line.split()
            if parts[0] == "YDOT":
                ydot_cxx[int(parts[1]) - 1] = float(parts[2])
            elif parts[0] == "JAC":
                jac_cxx[int(parts[1]) - 1, int(parts[2]) - 1] = float(parts[3])

        assert np.all(np.isfinite(ydot_cxx))
        assert np.all(np.isfinite(jac_cxx))

        abundances = np.array([Yp if n.raw == "p" else 0.6 / ((n_spec - 1) * n.A)
                               for n in cxx_net.unique_nuclei])
        state = _make_state(cxx_net.unique_nuclei, rho, T, abundances)
        ydot_rc_dict = cxx_net.evaluate_ydots(state)
        ydot_rc = np.array([ydot_rc_dict[n] for n in cxx_net.unique_nuclei])
        jac_rc = cxx_net.evaluate_jacobian(state)

        np.testing.assert_allclose(ydot_cxx, ydot_rc, rtol=1.e-11, atol=1.e-14)
        np.testing.assert_allclose(jac_cxx, jac_rc, rtol=1.e-11, atol=1.e-14)

        # Also verify C++ actual_jac column for H1 against C++ centered FD of actual_rhs
        if Yp > 0.0:
            step = 1.e-5 * Yp
            proc_p = subprocess.run([str(driver_bin), repr(rho), repr(T), repr(Yp + step)],
                                    check=True, capture_output=True, text=True)
            proc_m = subprocess.run([str(driver_bin), repr(rho), repr(T), repr(Yp - step)],
                                    check=True, capture_output=True, text=True)
            ydot_p = np.zeros(n_spec)
            ydot_m = np.zeros(n_spec)
            for line in proc_p.stdout.splitlines():
                parts = line.split()
                if parts[0] == "YDOT":
                    ydot_p[int(parts[1]) - 1] = float(parts[2])
            for line in proc_m.stdout.splitlines():
                parts = line.split()
                if parts[0] == "YDOT":
                    ydot_m[int(parts[1]) - 1] = float(parts[2])
            jp_idx = next(i for i, n in enumerate(cxx_net.unique_nuclei) if n.raw == "p")
            fd_col = (ydot_p - ydot_m) / (2.0 * step)
            np.testing.assert_allclose(jac_cxx[:, jp_idx], fd_col, rtol=1.e-7, atol=1.e-12)
