# Test the implementation of BlendedRate

import copy

import matplotlib.pyplot as plt
import numpy as np
import pytest
from pytest import approx

from pynucastro.nucdata import Composition, Nucleus
from pynucastro.rates import (BlendedRate, ReacLibRate, SingleSet,
                              TabularWeakLibrary, TemperatureTabularRate,
                              ThermoState)


class TestBlendedRate:

    @pytest.fixture(scope="class")
    @classmethod
    def weak_pairs(cls, reaclib_library):
        tlib = TabularWeakLibrary()

        pairs = {}
        for name, parent, daughter in [
            ("f20_ne20", "f20", "ne20"),      # Z = 9 (< 26), beta_neg
            ("na22_ne22", "na22", "ne22"),    # Z = 11 (< 26), ec / beta_pos
            ("fe55_mn55", "fe55", "mn55"),    # Z = 26 (>= 26 boundary), ec / beta_pos
            ("ni56_co56", "ni56", "co56"),    # Z = 28 (>= 26), ec / beta_pos
        ]:
            tab = tlib.get_rate_by_nuclei([Nucleus(parent)], [Nucleus(daughter)])
            low = reaclib_library.get_rate_by_nuclei([Nucleus(parent)], [Nucleus(daughter)])
            assert tab is not None and low is not None
            pairs[name] = (tab, low)

        return pairs

    def test_default_thresholds(self, weak_pairs):
        for name, expected_off, expected_on in [
            ("f20_ne20", 1.0e7, 2.0e7),
            ("na22_ne22", 1.0e7, 2.0e7),
            ("fe55_mn55", 6.3e7, 7.3e7),
            ("ni56_co56", 6.3e7, 7.3e7),
        ]:
            tab, low = weak_pairs[name]
            br = BlendedRate(tab, low)
            assert br.T_off == approx(expected_off)
            assert br.T_on == approx(expected_on)
            assert br.T9_off == approx(expected_off / 1.0e9)
            assert br.T9_on == approx(expected_on / 1.0e9)
            assert br.weak
            assert br.weak_type == tab.weak_type
            assert not br.use_ye_weighting
            assert br.dens_exp == 0
            assert not br.screening_pairs

    def test_custom_thresholds(self, weak_pairs):
        tab, low = weak_pairs["f20_ne20"]

        br_both = BlendedRate(tab, low, T_off=3.0e7, T_on=5.0e7)
        assert br_both.T_off == approx(3.0e7)
        assert br_both.T_on == approx(5.0e7)

        br_off = BlendedRate(tab, low, T_off=1.2e7)
        assert br_off.T_off == approx(1.2e7)
        assert br_off.T_on == approx(2.0e7)

        br_on = BlendedRate(tab, low, T_on=4.0e7)
        assert br_on.T_off == approx(1.0e7)
        assert br_on.T_on == approx(4.0e7)

    def test_validation_errors(self, weak_pairs, reaclib_library):
        tab_f20, low_f20 = weak_pairs["f20_ne20"]
        tab_na22, low_na22 = weak_pairs["na22_ne22"]

        with pytest.raises(TypeError):
            BlendedRate(low_f20, low_f20)

        with pytest.raises(TypeError):
            BlendedRate(tab_f20, tab_f20)

        with pytest.raises(ValueError):
            BlendedRate(tab_f20, low_na22)

        strong_rate = reaclib_library.get_rate_by_name("c12(a,g)o16")
        with pytest.raises(ValueError):
            BlendedRate(tab_f20, strong_rate)

        with pytest.raises(ValueError):
            BlendedRate(tab_na22, low_na22, T_off=0.0, T_on=2.0e7)

        with pytest.raises(ValueError):
            BlendedRate(tab_na22, low_na22, T_off=-1.0e7, T_on=2.0e7)

        with pytest.raises(ValueError):
            BlendedRate(tab_na22, low_na22, T_off=2.0e7, T_on=2.0e7)

        with pytest.raises(ValueError):
            BlendedRate(tab_na22, low_na22, T_off=3.0e7, T_on=2.0e7)

        with pytest.raises(ValueError):
            BlendedRate(tab_na22, low_na22, T_off=np.nan, T_on=2.0e7)

        br = BlendedRate(tab_f20, low_f20)
        with pytest.raises(ValueError):
            br.eval(1.5e7)
        with pytest.raises(ValueError):
            br.log_eval(1.5e7)

    def test_alpha_and_dalpha(self, weak_pairs):
        tab, low = weak_pairs["f20_ne20"]
        br = BlendedRate(tab, low)

        assert br.alpha(5.0e6) == 0.0
        assert br.alpha(1.0e7) == 0.0
        assert br.alpha(1.25e7) == approx(0.25)
        assert br.alpha(1.5e7) == approx(0.5)
        assert br.alpha(2.0e7) == 1.0
        assert br.alpha(5.0e8) == 1.0

        assert br.dalpha_dT(5.0e6) == 0.0
        assert br.dalpha_dT(1.0e7) == 0.0
        assert br.dalpha_dT(1.5e7) == approx(1.0 / (2.0e7 - 1.0e7))
        assert br.dalpha_dT(2.0e7) == 0.0
        assert br.dalpha_dT(5.0e8) == 0.0

    @pytest.mark.parametrize("pair_name", ["f20_ne20", "na22_ne22", "ni56_co56"])
    def test_regimes_and_continuity(self, weak_pairs, pair_name):
        tab, low = weak_pairs[pair_name]
        br = BlendedRate(tab, low)

        rho = 1.0e7
        comp = Composition([tab.reactants[0], tab.products[0]], init="uniform")

        # Pure low-T regime
        for T in (0.5 * br.T_off, br.T_off):
            assert br.eval(T, rho=rho, comp=comp) == approx(low.eval(T), rel=1.0e-14)

        # Linear blending regime
        for frac in (0.25, 0.5, 0.75):
            T = br.T_off + frac * (br.T_on - br.T_off)
            expected = frac * tab.eval(T, rho=rho, comp=comp) + (1.0 - frac) * low.eval(T)
            assert br.eval(T, rho=rho, comp=comp) == approx(expected, rel=1.0e-14)

        # Pure tabular regime
        for T in (br.T_on, 5.0 * br.T_on):
            assert br.eval(T, rho=rho, comp=comp) == approx(
                tab.eval(T, rho=rho, comp=comp), rel=1.0e-14
            )

        # Continuity across T_off and T_on
        eps = 1.0e-8
        assert br.eval(br.T_off * (1.0 - eps), rho=rho, comp=comp) == approx(
            br.eval(br.T_off, rho=rho, comp=comp), rel=1.0e-4
        )
        assert br.eval(br.T_off * (1.0 + eps), rho=rho, comp=comp) == approx(
            br.eval(br.T_off, rho=rho, comp=comp), rel=1.0e-4
        )
        assert br.eval(br.T_on * (1.0 - eps), rho=rho, comp=comp) == approx(
            br.eval(br.T_on, rho=rho, comp=comp), rel=1.0e-4
        )
        assert br.eval(br.T_on * (1.0 + eps), rho=rho, comp=comp) == approx(
            br.eval(br.T_on, rho=rho, comp=comp), rel=1.0e-4
        )

    @pytest.mark.parametrize("pair_name", ["f20_ne20", "na22_ne22", "ni56_co56"])
    def test_log_eval_and_rate_exponent(self, weak_pairs, pair_name):
        tab, low = weak_pairs[pair_name]
        br = BlendedRate(tab, low)

        rho = 5.0e6
        comp = Composition([tab.reactants[0], tab.products[0]], init="uniform")

        temps = [
            0.5 * br.T_off,
            br.T_off + 0.5 * (br.T_on - br.T_off),
            3.0 * br.T_on,
        ]
        for T in temps:
            r_val = br.eval(T, rho=rho, comp=comp)
            log_r = br.log_eval(T, rho=rho, comp=comp)
            assert np.exp(log_r) == approx(r_val, rel=1.0e-13)

            nu = br.get_rate_exponent(T, rho=rho, comp=comp)
            assert np.isfinite(nu)
            dT = 1.0e-5 * T
            r_hi = br.eval(T + dT, rho=rho, comp=comp)
            r_lo = br.eval(T - dT, rho=rho, comp=comp)
            nu_fd = (T / r_val) * (r_hi - r_lo) / (2.0 * dT)
            assert nu == approx(nu_fd, rel=1.0e-6, abs=1.0e-7)

    def test_nu_loss(self, weak_pairs):
        tab, low = weak_pairs["ni56_co56"]
        br = BlendedRate(tab, low)

        rho = 1.0e7
        comp = Composition([Nucleus("ni56"), Nucleus("co56")], init="uniform")

        assert br.get_nu_loss(ThermoState(rho=rho, T=5.0e7, comp=comp)) == 0.0
        assert br.get_nu_loss(ThermoState(rho=rho, T=br.T_off, comp=comp)) == 0.0

        T_mid = 0.5 * (br.T_off + br.T_on)
        st_mid = ThermoState(rho=rho, T=T_mid, comp=comp)
        assert br.get_nu_loss(st_mid) == approx(0.5 * tab.get_nu_loss(st_mid), rel=1.0e-14)

        st_hi = ThermoState(rho=rho, T=2.0e8, comp=comp)
        assert br.get_nu_loss(st_hi) == approx(tab.get_nu_loss(st_hi), rel=1.0e-14)

    @pytest.mark.parametrize("pair_name", ["f20_ne20", "na22_ne22", "ni56_co56"])
    def test_drate_drhoye_and_jacobian_fd(self, weak_pairs, pair_name):
        tab, low = weak_pairs[pair_name]
        br = BlendedRate(tab, low)

        parent, daughter = tab.reactants[0], tab.products[0]
        # Avoid landing on integer log10(rho*Ye) table grid points (bilinear kink)
        rho = 1.5e7
        comp = Composition([parent, daughter, Nucleus("he4")], init="uniform")

        temps = [
            0.5 * br.T_off,
            br.T_off + 0.4 * (br.T_on - br.T_off),
            3.0 * br.T_on,
        ]
        eps = 1.0e-6

        for T in temps:
            state = ThermoState(rho=rho, T=T, comp=comp)

            # Check dlambda / d(rho * Ye)
            drho = eps * rho
            r_hi = br.eval(T, rho=rho + drho, comp=comp)
            r_lo = br.eval(T, rho=rho - drho, comp=comp)
            dr_fd = (r_hi - r_lo) / (2.0 * drho * comp.ye)
            assert br.get_drate_drhoye(state) == approx(dr_fd, rel=1.0e-5, abs=1.0e-25)

            # Check eval_jacobian_term for every nucleus in composition
            # Note: network ODEs define Y_e = sum(Z_k Y_k) without renormalizing
            # by sum(A_k Y_k), whereas Composition.ye divides by sum(X).
            ymolar = comp.get_molar()
            for nuc in comp.X:
                dY = eps * ymolar[nuc]
                y_hi = dict(ymolar)
                y_hi[nuc] += dY
                ye_hi = sum(n.Z * v for n, v in y_hi.items())
                f_hi = y_hi[parent] * br.eval(T, rho=rho * ye_hi / comp.ye, comp=comp)

                y_lo = dict(ymolar)
                y_lo[nuc] -= dY
                ye_lo = sum(n.Z * v for n, v in y_lo.items())
                f_lo = y_lo[parent] * br.eval(T, rho=rho * ye_lo / comp.ye, comp=comp)

                j_fd = (f_hi - f_lo) / (2.0 * dY)
                j_an = br.eval_jacobian_term(state, nuc)
                assert j_an == approx(j_fd, rel=1.0e-5, abs=1.0e-25)

    def test_ye_weighted_low_t_rate(self, weak_pairs):
        tab, _ = weak_pairs["na22_ne22"]

        # Construct a matching ReacLib electron-capture rate with use_ye_weighting=True
        ss = SingleSet([-18.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0],
                       labelprops="testw ")
        low_ec = ReacLibRate(reactants=[Nucleus("na22")],
                             products=[Nucleus("ne22")],
                             sets=[ss],
                             weak_type="electron_capture",
                             label="testec")
        assert low_ec.use_ye_weighting

        br = BlendedRate(tab, low_ec)
        rho = 5.0e6
        comp = Composition([Nucleus("na22"), Nucleus("ne22"), Nucleus("he4")],
                           init="uniform")
        eps = 1.0e-6

        for T in (5.0e6, 1.4e7, 5.0e7):
            state = ThermoState(rho=rho, T=T, comp=comp)
            r_val = br.eval(T, rho=rho, comp=comp)
            assert np.exp(br.log_eval(T, rho=rho, comp=comp)) == approx(r_val, rel=1.0e-13)

            if T <= br.T_off:
                assert r_val == approx(rho * comp.ye * low_ec.eval(T), rel=1.0e-14)

            # Central FD check on drate/d(rho Ye)
            drho = eps * rho
            dr_fd = (
                br.eval(T, rho=rho + drho, comp=comp) -
                br.eval(T, rho=rho - drho, comp=comp)
            ) / (2.0 * drho * comp.ye)
            assert br.get_drate_drhoye(state) == approx(dr_fd, rel=1.0e-5, abs=1.0e-25)

            # Central FD check on Jacobian terms with Y_e = sum(Z_k Y_k)
            parent = Nucleus("na22")
            ymolar = comp.get_molar()
            for nuc in comp.X:
                dY = eps * ymolar[nuc]
                y_hi = dict(ymolar)
                y_hi[nuc] += dY
                ye_hi = sum(n.Z * v for n, v in y_hi.items())
                f_hi = y_hi[parent] * br.eval(T, rho=rho * ye_hi / comp.ye, comp=comp)

                y_lo = dict(ymolar)
                y_lo[nuc] -= dY
                ye_lo = sum(n.Z * v for n, v in y_lo.items())
                f_lo = y_lo[parent] * br.eval(T, rho=rho * ye_lo / comp.ye, comp=comp)

                j_fd = (f_hi - f_lo) / (2.0 * dY)
                assert br.eval_jacobian_term(state, nuc) == approx(
                    j_fd, rel=1.0e-5, abs=1.0e-25
                )

    def test_temperature_tabular_low_t(self, weak_pairs):
        tab, low = weak_pairs["f20_ne20"]

        t_grid = np.array([1.0e6, 1.0e7, 2.0e7, 1.0e8])
        r_grid = np.array([low.eval(T) for T in t_grid])
        ttab = TemperatureTabularRate(
            np.log(t_grid / 1.0e9),
            np.log(r_grid),
            reactants=tab.reactants,
            products=tab.products,
            weak_type="beta_neg",
            label="temptab",
        )

        br = BlendedRate(tab, ttab)
        rho = 1.0e6
        comp = Composition([Nucleus("f20"), Nucleus("ne20")], init="uniform")

        assert br.eval(5.0e6, rho=rho, comp=comp) == approx(ttab.eval(5.0e6), rel=1.0e-13)
        assert br.eval(1.5e7, rho=rho, comp=comp) == approx(
            0.5 * tab.eval(1.5e7, rho=rho, comp=comp) + 0.5 * ttab.eval(1.5e7),
            rel=1.0e-13,
        )
        assert br.eval(5.0e7, rho=rho, comp=comp) == approx(
            tab.eval(5.0e7, rho=rho, comp=comp), rel=1.0e-13
        )

    def test_copy_equality_hash_add_children_and_plot(self, weak_pairs):
        tab, low = weak_pairs["f20_ne20"]
        br1 = BlendedRate(tab, low, description="F20 beta- blend")
        br2 = BlendedRate(tab, low)
        br3 = BlendedRate(tab, low, T_off=1.2e7, T_on=2.5e7)
        br_copy = copy.copy(br1)

        assert br1 == br2
        assert hash(br1) == hash(br2)
        assert br1 == br_copy
        assert br1 != br3
        assert br1 != tab
        assert tab != br1
        assert br1 != low
        assert low != br1

        assert br1.get_child_rates() == [tab, low]
        assert br_copy.tabular_rate is not br1.tabular_rate
        assert br_copy.low_t_rate is not br1.low_t_rate

        with pytest.raises(NotImplementedError):
            _ = br1 + br2

        comp = Composition([Nucleus("f20"), Nucleus("ne20")], init="uniform")
        fig = br1.plot(rho=1.0e7, comp=comp)
        assert fig is not None
        plt.close(fig)
