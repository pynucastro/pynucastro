# test the implementation of BetaLimitedRate

import copy
import math

import pytest
from pytest import approx

from pynucastro.nucdata import Composition, Nucleus
from pynucastro.rates import (BetaLimitedRate, BranchedRate, ModifiedRate,
                              ThermoState)
from pynucastro.screening import chugunov_2007


def _centered_fd_flux(rate, rho, T, comp, target_nuc, eps=1.e-6,
                      screen_func=None):
    """Compute a centered finite difference of rate.eval_full_rate wrt Y(target_nuc)."""

    ymolar = comp.get_molar()
    step = eps * max(abs(ymolar[target_nuc]), 1.0)

    nuclei = list(comp.X)
    comp_p = Composition(nuclei)
    comp_m = Composition(nuclei)
    for nuc in nuclei:
        comp_p[nuc] = comp[nuc]
        comp_m[nuc] = comp[nuc]

    comp_p[target_nuc] = (ymolar[target_nuc] + step) * target_nuc.A
    comp_m[target_nuc] = (ymolar[target_nuc] - step) * target_nuc.A

    flux_p = rate.eval_full_rate(ThermoState(rho=rho, T=T, comp=comp_p),
                                 screen_func=screen_func)
    flux_m = rate.eval_full_rate(ThermoState(rho=rho, T=T, comp=comp_m),
                                 screen_func=screen_func)
    return (flux_p - flux_m) / (2.0 * step)


class TestBetaLimitedRate:
    @pytest.fixture(scope="class")
    @classmethod
    def raw_rates(cls, reaclib_library):
        rn14pg = reaclib_library.get_rate_by_name("n14(p,g)o15")
        ro15betap = reaclib_library.get_rate_by_name("o15(,)n15")
        ro14betap = reaclib_library.get_rate_by_name("o14(,)n14")

        return {"n14(p,g)o15": rn14pg,
                "o15(,)n15": ro15betap,
                "o14(,)n14": ro14betap}

    @pytest.fixture(scope="class")
    @classmethod
    def beta_limited_rate(cls, raw_rates):

        rn14pg_betalim = BetaLimitedRate(raw_rates["n14(p,g)o15"],
                                         [raw_rates["o15(,)n15"], raw_rates["o14(,)n14"]],
                                         limiter_nucleus="p",
                                         description="N14(p,g)O15 limited by O14(β+) and O15(β+)")

        return rn14pg_betalim

    def test_rates(self, raw_rates, beta_limited_rate):

        b = beta_limited_rate
        assert b.underlying_rate == raw_rates["n14(p,g)o15"]
        assert raw_rates["o15(,)n15"] in b.beta_limiting_rates
        assert raw_rates["o14(,)n14"] in b.beta_limiting_rates

    def test_get_child_rates(self, beta_limited_rate):

        assert len(beta_limited_rate.get_child_rates()) == 3

    def test_rate_comp_dependence_and_copy(self, beta_limited_rate):

        p = Nucleus("p")
        assert beta_limited_rate.rate_comp_dependence == [p]

        copied = copy.copy(beta_limited_rate)
        assert copied.rate_comp_dependence == [p]
        assert copied.rate_comp_dependence is not beta_limited_rate.rate_comp_dependence

    def test_limiting(self, raw_rates, beta_limited_rate):

        b = beta_limited_rate
        r0 = raw_rates["n14(p,g)o15"]

        # at low temperatures, our beta-limited rate should just give
        # us the underlying rate
        rho = 100
        T = 2.e7
        comp = Composition(["p", "he4", "c12", "n14", "o16"], init="solar")

        assert b.eval(T, rho=rho, comp=comp) == r0.eval(T)

        # at high-temperatures, we should be beta-limited, the rate
        # will be independent of T

        T1 = 2.e8
        T2 = 5.e8

        assert b.eval(T1, rho=rho, comp=comp) == b.eval(T2, rho=rho, comp=comp)

    def test_jacobian_single_beta_capped(self, raw_rates):
        """Verify capped beta-limited flux has zero derivative wrt limiter abundance."""

        r = BetaLimitedRate(raw_rates["n14(p,g)o15"],
                            [raw_rates["o15(,)n15"]],
                            limiter_nucleus="p")

        p = Nucleus("p")
        n14 = Nucleus("n14")
        comp = Composition([p, n14])
        comp[p] = 0.7
        comp[n14] = 0.3

        rho = 100.0
        T = 5.e8
        state = ThermoState(rho=rho, T=T, comp=comp)

        dflux_dp = r.eval_jacobian_term(state, p)
        fd_dp = _centered_fd_flux(r, rho, T, comp, p)

        assert abs(dflux_dp - fd_dp) < 1.e-10
        assert abs(dflux_dp) < 1.e-14

        lam_beta = raw_rates["o15(,)n15"].eval(T)
        assert r.eval_rate_comp_deriv(state, p) == approx(-lam_beta / (rho * comp.get_molar()[p]**2),
                                                          rel=1.e-12)
        assert r.eval_rate_comp_deriv(state, n14) == 0.0
        assert r.eval_jacobian_term(state, n14) == approx(lam_beta, rel=1.e-12)

    @pytest.mark.parametrize("T, expect_limited", [(2.e7, False), (2.e8, True), (5.e8, True)])
    def test_jacobian_multi_beta_fd(self, beta_limited_rate, T, expect_limited):
        """Compare eval_jacobian_term against centered FD in both regimes."""

        p = Nucleus("p")
        n14 = Nucleus("n14")
        comp = Composition([p, n14])
        comp[p] = 0.7
        comp[n14] = 0.3

        rho = 100.0
        state = ThermoState(rho=rho, T=T, comp=comp)

        drate_dp = beta_limited_rate.eval_rate_comp_deriv(state, p)
        if expect_limited:
            rate_val = beta_limited_rate.eval(T, rho=rho, comp=comp)
            assert drate_dp == approx(-rate_val / comp.get_molar()[p], rel=1.e-12)
        else:
            assert drate_dp == 0.0

        for nuc in (p, n14):
            analytic = beta_limited_rate.eval_jacobian_term(state, nuc)
            numerical = _centered_fd_flux(beta_limited_rate, rho, T, comp, nuc)
            assert analytic == approx(numerical, rel=1.e-7, abs=1.e-12)

    def test_zero_limiter_abundance(self, raw_rates, beta_limited_rate):
        """Zero limiter abundance selects the uncapped branch without dividing by zero."""

        p = Nucleus("p")
        n14 = Nucleus("n14")
        comp = Composition([p, n14])
        comp[p] = 0.0
        comp[n14] = 1.0

        rho = 100.0
        T = 5.e8
        state = ThermoState(rho=rho, T=T, comp=comp)

        r0 = raw_rates["n14(p,g)o15"].eval(T)
        assert beta_limited_rate.eval(T, rho=rho, comp=comp) == approx(r0, rel=1.e-14)
        assert beta_limited_rate.eval_rate_comp_deriv(state, p) == 0.0

        expected_dflux_dp = rho * comp.get_molar()[n14] * r0
        assert beta_limited_rate.eval_jacobian_term(state, p) == approx(expected_dflux_dp,
                                                                        rel=1.e-14)
        assert beta_limited_rate.eval_jacobian_term(state, n14) == 0.0

        # Confirm right-sided finite difference inside the uncapped window Y_p << lambda_beta/(rho*r0)
        lambdas = [r.eval(T) for r in beta_limited_rate.beta_limiting_rates]
        lam_tot = 1.0 / sum(1.0 / lam for lam in lambdas)
        eps_y = 0.1 * lam_tot / (rho * r0)
        comp_eps = Composition([p, n14])
        comp_eps[p] = eps_y * p.A
        comp_eps[n14] = 1.0
        right_fd = (beta_limited_rate.eval_full_rate(ThermoState(rho=rho, T=T, comp=comp_eps)) -
                    beta_limited_rate.eval_full_rate(state)) / eps_y
        assert beta_limited_rate.eval_jacobian_term(state, p) == approx(right_fd, rel=1.e-12)

    def test_exact_threshold_branch_convention(self, raw_rates):
        """At exact equality r0 * rho * Y_limiter == lambda_beta_tot, select capped branch."""

        r = BetaLimitedRate(raw_rates["n14(p,g)o15"],
                            [raw_rates["o15(,)n15"]],
                            limiter_nucleus="p")

        p = Nucleus("p")
        n14 = Nucleus("n14")
        T = 1.e8
        r0 = raw_rates["n14(p,g)o15"].eval(T)
        lam_beta = raw_rates["o15(,)n15"].eval(T)

        # Pick Y_p = 0.5 and rho so that r0 * rho * Y_p sits right at lambda_beta
        Y_p = 0.5
        rho_thresh = lam_beta / (r0 * Y_p)
        if r0 * (rho_thresh * Y_p) < lam_beta:
            rho_thresh = math.nextafter(rho_thresh, math.inf)
        rho_below = math.nextafter(rho_thresh, 0.0)
        assert r0 * (rho_thresh * Y_p) >= lam_beta
        assert r0 * (rho_below * Y_p) < lam_beta

        comp = Composition([p, n14])
        comp[p] = Y_p * p.A
        comp[n14] = 0.5

        state_at = ThermoState(rho=rho_thresh, T=T, comp=comp)
        rate_at = r.eval(T, rho=rho_thresh, comp=comp)
        assert r.eval_rate_comp_deriv(state_at, p) == approx(-rate_at / Y_p, rel=1.e-14)
        assert abs(r.eval_jacobian_term(state_at, p)) < 1.e-14

        state_below = ThermoState(rho=rho_below, T=T, comp=comp)
        assert r.eval(T, rho=rho_below, comp=comp) == r0
        assert r.eval_rate_comp_deriv(state_below, p) == 0.0
        assert r.eval_jacobian_term(state_below, p) == approx(
            rho_below * comp.get_molar()[n14] * r0, rel=1.e-14
        )

    def test_identical_reactants_beta_limited(self, reaclib_library):
        """Identical-reactant beta-limited flux has dF/dY = 0.5 * lambda_beta when capped."""

        rc12c12 = reaclib_library.get_rate_by_name("c12(c12,a)ne20")
        ro15betap = reaclib_library.get_rate_by_name("o15(,)n15")
        r = BetaLimitedRate(rc12c12, [ro15betap], limiter_nucleus="c12")

        c12 = Nucleus("c12")
        comp = Composition([c12])
        comp[c12] = 1.0

        rho = 1.e6
        T = 3.e9
        state = ThermoState(rho=rho, T=T, comp=comp)

        lam_beta = ro15betap.eval(T)
        analytic = r.eval_jacobian_term(state, c12)
        numerical = _centered_fd_flux(r, rho, T, comp, c12)

        assert analytic == approx(0.5 * lam_beta, rel=1.e-12)
        assert analytic == approx(numerical, rel=1.e-7, abs=1.e-12)

    def test_composed_modified_and_branched_jacobian(self, reaclib_library, beta_limited_rate):
        """Verify rate_comp_dependence propagates through ModifiedRate and BranchedRate."""

        p = Nucleus("p")
        n14 = Nucleus("n14")
        n15 = Nucleus("n15")
        he4 = Nucleus("he4")
        c12 = Nucleus("c12")
        o16 = Nucleus("o16")

        rn15pa = reaclib_library.get_rate_by_name("n15(p,a)c12")
        rn15pg = reaclib_library.get_rate_by_name("n15(p,g)o16")
        ro15betap = reaclib_library.get_rate_by_name("o15(,)n15")

        # 1. ModifiedRate wrapping BetaLimitedRate
        mod_rate = ModifiedRate(beta_limited_rate,
                                new_products=[c12, he4],
                                stoichiometry={p: 2})
        assert mod_rate.rate_comp_dependence == [p]
        mod_copy = copy.copy(mod_rate)
        assert mod_copy.rate_comp_dependence == [p]
        assert mod_copy.rate_comp_dependence is not mod_rate.rate_comp_dependence

        # 2. ModifiedRate with limiter nucleus excluded from ydot term
        mod_no_ydot = ModifiedRate(beta_limited_rate,
                                   new_products=[n15],
                                   not_in_ydot_term=[p])
        assert mod_no_ydot.rate_comp_dependence == [p]

        # 3. BranchedRate wrapping BetaLimitedRate as underlying_rate
        br_underlying = BranchedRate(beta_limited_rate,
                                     primary_branch=rn15pa,
                                     other_branch=rn15pg,
                                     stoichiometry={p: 2})
        assert br_underlying.rate_comp_dependence == [p]
        br_copy = copy.copy(br_underlying)
        assert br_copy.rate_comp_dependence == [p]
        assert br_copy.rate_comp_dependence is not br_underlying.rate_comp_dependence

        # 4. BranchedRate whose primary_branch is itself beta-limited (df/dY_p != 0)
        rn15pa_lim = BetaLimitedRate(rn15pa, [ro15betap], limiter_nucleus="p")
        br_branch_lim = BranchedRate(reaclib_library.get_rate_by_name("n14(p,g)o15"),
                                     primary_branch=rn15pa_lim,
                                     other_branch=rn15pg,
                                     stoichiometry={p: 2})
        assert br_branch_lim.rate_comp_dependence == [p]

        # 5. Nested ModifiedRate(BranchedRate(BetaLimitedRate))
        nested_mod_br = ModifiedRate(br_underlying,
                                     new_products=[o16],
                                     stoichiometry={p: 2})
        assert nested_mod_br.rate_comp_dependence == [p]

        nuclei = [p, he4, c12, n14, n15, o16]
        comp = Composition(nuclei)
        for nuc in nuclei:
            comp[nuc] = 1.0 / len(nuclei)
        rho = 200.0

        for T in (2.e7, 5.e8):
            state = ThermoState(rho=rho, T=T, comp=comp)
            for rate in (mod_rate, mod_no_ydot, br_underlying, br_branch_lim, nested_mod_br):
                for nuc in (p, n14):
                    analytic = rate.eval_jacobian_term(state, nuc)
                    numerical = _centered_fd_flux(rate, rho, T, comp, nuc)
                    assert analytic == approx(numerical, rel=1.e-7, abs=1.e-12)

            # Also verify ModifiedRate(BetaLimitedRate) with screening enabled
            for nuc in (p, n14, o16):
                analytic = mod_rate.eval_jacobian_term(state, nuc, screen_func=chugunov_2007)
                numerical = _centered_fd_flux(mod_rate, rho, T, comp, nuc, screen_func=chugunov_2007)
                assert analytic == approx(numerical, rel=1.e-6, abs=1.e-12)
