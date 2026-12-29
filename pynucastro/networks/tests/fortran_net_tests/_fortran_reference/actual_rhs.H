#ifndef ACTUAL_RHS_H
#define ACTUAL_RHS_H

#include <amrex_bridge.H>

#include <actual_network.H>
#include <burn_type.H>
#include <screen.H>
#include <rate_type.H>
#include <approximate_rates.H>
#include <modified_rates.H>
#include <branched_rates.H>
#include <beta_limited_rates.H>
#include <blended_rates.H>
#include <reaclib_rates.H>
#include <derived_rates.H>
#include <table_rates.H>
#include <tabular_weak_rates.H>
#include <fill_rates.H>

template<class T>
inline
void ener_gener_rate(T const& dydt, Real& enuc)
{

    // Computes the instantaneous energy generation rate (from the nuclei)

    // This is basically e = m c**2

    enuc = 0.0_rt;

    for (int n = 1; n <= NumSpec; ++n) {
        enuc += dydt(n) * network::mion(n);
    }

    enuc *= C::enuc_conv2;
}


#ifdef SCREENING
template <int do_T_derivatives, typename T>
inline
void evaluate_screening(const burn_t& state,
                        const Array1D<Real, 1, NumSpec>& Y,
                        T& rate_eval) {

    using namespace Rates;
    using namespace Species;

    // Evaluating screening factors

    using number_t = std::conditional_t<std::is_same_v<T, rate_derivs_t>, screening_dual_t, Real>;
    plasma_state_t<number_t> pstate{};
    fill_plasma_state(pstate, state.T, state.rho, Y);

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 11.0_rt, 23.0_rt);
        auto log_scor = actual_log_screen(pstate, scn_fac);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.log_screen(k_p_Na23) = log_scor.value;
            rate_eval.dlog_screen_dYe(k_p_Na23) = log_scor.deriv.d1;
            rate_eval.dlog_screen_dS2(k_p_Na23) = log_scor.deriv.d2;
        } else {
            rate_eval.log_screen(k_p_Na23) = log_scor;
        }
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 6.0_rt, 12.0_rt);
        auto log_scor = actual_log_screen(pstate, scn_fac);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.log_screen(k_He4_C12) = log_scor.value;
            rate_eval.dlog_screen_dYe(k_He4_C12) = log_scor.deriv.d1;
            rate_eval.dlog_screen_dS2(k_He4_C12) = log_scor.deriv.d2;
        } else {
            rate_eval.log_screen(k_He4_C12) = log_scor;
        }
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(6.0_rt, 12.0_rt, 6.0_rt, 12.0_rt);
        auto log_scor = actual_log_screen(pstate, scn_fac);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.log_screen(k_C12_C12) = log_scor.value;
            rate_eval.dlog_screen_dYe(k_C12_C12) = log_scor.deriv.d1;
            rate_eval.dlog_screen_dS2(k_C12_C12) = log_scor.deriv.d2;
        } else {
            rate_eval.log_screen(k_C12_C12) = log_scor;
        }
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 10.0_rt, 20.0_rt);
        auto log_scor = actual_log_screen(pstate, scn_fac);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.log_screen(k_He4_Ne20) = log_scor.value;
            rate_eval.dlog_screen_dYe(k_He4_Ne20) = log_scor.deriv.d1;
            rate_eval.dlog_screen_dS2(k_He4_Ne20) = log_scor.deriv.d2;
        } else {
            rate_eval.log_screen(k_He4_Ne20) = log_scor;
        }
    }

}
#endif


template <int do_T_derivatives, typename T>
inline
void evaluate_rates(const burn_t& state, T& rate_eval) {

    using namespace Rates;

    // create molar fractions

    Array1D<Real, 1, NumSpec> Y;
    for (int n = 1; n <= NumSpec; ++n) {
        Y(n) = state.xn[n-1] * aion_inv[n-1];
    }

    assert(state.y_e != 0.0);

    [[maybe_unused]] Real rhoy = state.rho * state.y_e;
    [[maybe_unused]] Real temp = state.T;

    // Precompute screening terms

#ifdef SCREENING
    evaluate_screening<do_T_derivatives, T>(state, Y, rate_eval);
#endif

    const tf_t tfactors = evaluate_tfactors(state.T);

    // Fill in different rates

    rate_util::fill_rates(tfactors, state.T, state.rho, rhoy, Y, rate_eval);

}

inline
void rhs_nuc(const burn_t& state,
             Array1D<Real, 1, NumSpec>& ydot_nuc,
             const Array1D<Real, 1, NumSpec>& Y,
             const Array1D<Real, 1, Rates::NumRates>& screened_rates) {

    using namespace Rates;
    using namespace Species;

    ydot_nuc(N) =
        (-screened_rates(k_Mg23_n_to_Mg24_reaclib)*Y(Mg23)*Y(N)*state.rho + screened_rates(k_Mg24_to_n_Mg23_derived)*Y(Mg24)) +
        -screened_rates(k_n_to_p_beta_neg_reaclib)*Y(N) +
        0.5*screened_rates(k_C12_C12_to_n_Mg23_reaclib)*std::pow(Y(C12), 2)*state.rho;

    ydot_nuc(H1) =
        (0.5*screened_rates(k_C12_C12_to_p_Na23_reaclib)*std::pow(Y(C12), 2)*state.rho + -screened_rates(k_Na23_p_to_C12_C12_derived)*Y(Na23)*Y(H1)*state.rho) +
        screened_rates(k_n_to_p_beta_neg_reaclib)*Y(N);

    ydot_nuc(He4) =
        (0.5*screened_rates(k_C12_C12_to_He4_Ne20_reaclib)*std::pow(Y(C12), 2)*state.rho + -screened_rates(k_Ne20_He4_to_C12_C12_derived)*Y(He4)*Y(Ne20)*state.rho) +
        (-screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*Y(He4)*state.rho + screened_rates(k_O16_to_He4_C12_derived)*Y(O16)) +
        (-screened_rates(k_Ne20_He4_to_Mg24_reaclib)*Y(He4)*Y(Ne20)*state.rho + screened_rates(k_Mg24_to_He4_Ne20_derived)*Y(Mg24));

    ydot_nuc(C12) =
        (-screened_rates(k_C12_C12_to_He4_Ne20_reaclib)*std::pow(Y(C12), 2)*state.rho + 2.0*screened_rates(k_Ne20_He4_to_C12_C12_derived)*Y(He4)*Y(Ne20)*state.rho) +
        (-screened_rates(k_C12_C12_to_p_Na23_reaclib)*std::pow(Y(C12), 2)*state.rho + 2.0*screened_rates(k_Na23_p_to_C12_C12_derived)*Y(Na23)*Y(H1)*state.rho) +
        (-screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*Y(He4)*state.rho + screened_rates(k_O16_to_He4_C12_derived)*Y(O16)) +
        -screened_rates(k_C12_C12_to_n_Mg23_reaclib)*std::pow(Y(C12), 2)*state.rho;

    ydot_nuc(O16) =
        (screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*Y(He4)*state.rho + -screened_rates(k_O16_to_He4_C12_derived)*Y(O16));

    ydot_nuc(Ne20) =
        (0.5*screened_rates(k_C12_C12_to_He4_Ne20_reaclib)*std::pow(Y(C12), 2)*state.rho + -screened_rates(k_Ne20_He4_to_C12_C12_derived)*Y(He4)*Y(Ne20)*state.rho) +
        (-screened_rates(k_Ne20_He4_to_Mg24_reaclib)*Y(He4)*Y(Ne20)*state.rho + screened_rates(k_Mg24_to_He4_Ne20_derived)*Y(Mg24));

    ydot_nuc(Na23) =
        (0.5*screened_rates(k_C12_C12_to_p_Na23_reaclib)*std::pow(Y(C12), 2)*state.rho + -screened_rates(k_Na23_p_to_C12_C12_derived)*Y(Na23)*Y(H1)*state.rho);

    ydot_nuc(Mg23) =
        (-screened_rates(k_Mg23_n_to_Mg24_reaclib)*Y(Mg23)*Y(N)*state.rho + screened_rates(k_Mg24_to_n_Mg23_derived)*Y(Mg24)) +
        0.5*screened_rates(k_C12_C12_to_n_Mg23_reaclib)*std::pow(Y(C12), 2)*state.rho;

    ydot_nuc(Mg24) =
        (screened_rates(k_Ne20_He4_to_Mg24_reaclib)*Y(He4)*Y(Ne20)*state.rho + -screened_rates(k_Mg24_to_He4_Ne20_derived)*Y(Mg24)) +
        (screened_rates(k_Mg23_n_to_Mg24_reaclib)*Y(Mg23)*Y(N)*state.rho + -screened_rates(k_Mg24_to_n_Mg23_derived)*Y(Mg24));

}


inline
void actual_rhs (burn_t& state, Array1D<Real, 1, NumSpec>& ydot, Real& enu_weak)
{

    using namespace Rates;

    compute_ye(state);

    for (int i = 1; i <= NumSpec; ++i) {
        ydot(i) = 0.0_rt;
    }


    // Set molar abundances
    Array1D<Real, 1, NumSpec> Y;
    for (int i = 1; i <= NumSpec; ++i) {
        Y(i) = state.xn[i-1] * aion_inv[i-1];
    }

    // build the rates

    rate_t rate_eval;

    constexpr int do_T_derivatives = 0;
    evaluate_rates<do_T_derivatives, rate_t>(state, rate_eval);

    rhs_nuc(state, ydot, Y, rate_eval.screened_rates);

    // enu_weak is the neutrino losses from the weak rates.  it is
    // already negative, so it should just be added to the energy from
    // the mass difference / composition changes.
    enu_weak = rate_eval.enuc_weak;

}


template<class MatrixType>
inline
void jac_nuc(const burn_t& state,
             MatrixType& jac,
             const Array1D<Real, 1, NumSpec>& Y,
             const rate_derivs_t& rate_eval)
{

    using namespace Rates;
    using namespace Species;

    const auto& screened_rates = rate_eval.screened_rates;

    Real scratch;

    // n row

    scratch = -screened_rates(k_Mg23_n_to_Mg24_reaclib)*Y(Mg23)*state.rho
              - screened_rates(k_n_to_p_beta_neg_reaclib);
    jac.set(N, N, scratch);

    jac.set(N, H1, 0.0);

    jac.set(N, He4, 0.0);

    scratch = 1.0*screened_rates(k_C12_C12_to_n_Mg23_reaclib)*Y(C12)*state.rho;
    jac.set(N, C12, scratch);

    jac.set(N, O16, 0.0);

    jac.set(N, Ne20, 0.0);

    jac.set(N, Na23, 0.0);

    scratch = -screened_rates(k_Mg23_n_to_Mg24_reaclib)*Y(N)*state.rho;
    jac.set(N, Mg23, scratch);

    scratch = screened_rates(k_Mg24_to_n_Mg23_derived);
    jac.set(N, Mg24, scratch);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        Real dscreen_ydot_dYe{};
        Real dscreen_ydot_dS2{};
        {
            const Real flux = 0.5*screened_rates(k_C12_C12_to_n_Mg23_reaclib)*std::pow(Y(C12), 2)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_C12_C12));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_C12_C12));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const Real Z = zion[jcol-1];
            jac.add(N, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // p row

    scratch = screened_rates(k_n_to_p_beta_neg_reaclib);
    jac.set(H1, N, scratch);

    scratch = -screened_rates(k_Na23_p_to_C12_C12_derived)*Y(Na23)*state.rho;
    jac.set(H1, H1, scratch);

    jac.set(H1, He4, 0.0);

    scratch = 1.0*screened_rates(k_C12_C12_to_p_Na23_reaclib)*Y(C12)*state.rho;
    jac.set(H1, C12, scratch);

    jac.set(H1, O16, 0.0);

    jac.set(H1, Ne20, 0.0);

    scratch = -screened_rates(k_Na23_p_to_C12_C12_derived)*Y(H1)*state.rho;
    jac.set(H1, Na23, scratch);

    jac.set(H1, Mg23, 0.0);

    jac.set(H1, Mg24, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        Real dscreen_ydot_dYe{};
        Real dscreen_ydot_dS2{};
        {
            const Real flux = 0.5*screened_rates(k_C12_C12_to_p_Na23_reaclib)*std::pow(Y(C12), 2)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_C12_C12));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_C12_C12));
        }
        {
            const Real flux = -screened_rates(k_Na23_p_to_C12_C12_derived)*Y(Na23)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_Na23));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_Na23));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const Real Z = zion[jcol-1];
            jac.add(H1, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // He4 row

    jac.set(He4, N, 0.0);

    jac.set(He4, H1, 0.0);

    scratch = -screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*state.rho
              - screened_rates(k_Ne20_He4_to_C12_C12_derived)*Y(Ne20)*state.rho
              - screened_rates(k_Ne20_He4_to_Mg24_reaclib)*Y(Ne20)*state.rho;
    jac.set(He4, He4, scratch);

    scratch = 1.0*screened_rates(k_C12_C12_to_He4_Ne20_reaclib)*Y(C12)*state.rho
              - screened_rates(k_C12_He4_to_O16_reaclib)*Y(He4)*state.rho;
    jac.set(He4, C12, scratch);

    scratch = screened_rates(k_O16_to_He4_C12_derived);
    jac.set(He4, O16, scratch);

    scratch = -screened_rates(k_Ne20_He4_to_C12_C12_derived)*Y(He4)*state.rho
              - screened_rates(k_Ne20_He4_to_Mg24_reaclib)*Y(He4)*state.rho;
    jac.set(He4, Ne20, scratch);

    jac.set(He4, Na23, 0.0);

    jac.set(He4, Mg23, 0.0);

    scratch = screened_rates(k_Mg24_to_He4_Ne20_derived);
    jac.set(He4, Mg24, scratch);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        Real dscreen_ydot_dYe{};
        Real dscreen_ydot_dS2{};
        {
            const Real flux = 0.5*screened_rates(k_C12_C12_to_He4_Ne20_reaclib)*std::pow(Y(C12), 2)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_C12_C12));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_C12_C12));
        }
        {
            const Real flux = -screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*Y(He4)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_C12));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_C12));
        }
        {
            const Real flux = -screened_rates(k_Ne20_He4_to_Mg24_reaclib)*Y(He4)*Y(Ne20)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_Ne20));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_Ne20));
        }
        {
            const Real flux = -screened_rates(k_Ne20_He4_to_C12_C12_derived)*Y(He4)*Y(Ne20)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_Ne20));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_Ne20));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const Real Z = zion[jcol-1];
            jac.add(He4, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // C12 row

    jac.set(C12, N, 0.0);

    scratch = 2.0*screened_rates(k_Na23_p_to_C12_C12_derived)*Y(Na23)*state.rho;
    jac.set(C12, H1, scratch);

    scratch = -screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*state.rho
              + 2.0*screened_rates(k_Ne20_He4_to_C12_C12_derived)*Y(Ne20)*state.rho;
    jac.set(C12, He4, scratch);

    scratch = -2.0*screened_rates(k_C12_C12_to_He4_Ne20_reaclib)*Y(C12)*state.rho
              - 2.0*screened_rates(k_C12_C12_to_n_Mg23_reaclib)*Y(C12)*state.rho
              - 2.0*screened_rates(k_C12_C12_to_p_Na23_reaclib)*Y(C12)*state.rho
              - screened_rates(k_C12_He4_to_O16_reaclib)*Y(He4)*state.rho;
    jac.set(C12, C12, scratch);

    scratch = screened_rates(k_O16_to_He4_C12_derived);
    jac.set(C12, O16, scratch);

    scratch = 2.0*screened_rates(k_Ne20_He4_to_C12_C12_derived)*Y(He4)*state.rho;
    jac.set(C12, Ne20, scratch);

    scratch = 2.0*screened_rates(k_Na23_p_to_C12_C12_derived)*Y(H1)*state.rho;
    jac.set(C12, Na23, scratch);

    jac.set(C12, Mg23, 0.0);

    jac.set(C12, Mg24, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        Real dscreen_ydot_dYe{};
        Real dscreen_ydot_dS2{};
        {
            const Real flux = -screened_rates(k_C12_C12_to_He4_Ne20_reaclib)*std::pow(Y(C12), 2)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_C12_C12));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_C12_C12));
        }
        {
            const Real flux = -screened_rates(k_C12_C12_to_n_Mg23_reaclib)*std::pow(Y(C12), 2)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_C12_C12));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_C12_C12));
        }
        {
            const Real flux = -screened_rates(k_C12_C12_to_p_Na23_reaclib)*std::pow(Y(C12), 2)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_C12_C12));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_C12_C12));
        }
        {
            const Real flux = -screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*Y(He4)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_C12));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_C12));
        }
        {
            const Real flux = 2.0*screened_rates(k_Ne20_He4_to_C12_C12_derived)*Y(He4)*Y(Ne20)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_Ne20));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_Ne20));
        }
        {
            const Real flux = 2.0*screened_rates(k_Na23_p_to_C12_C12_derived)*Y(Na23)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_Na23));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_Na23));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const Real Z = zion[jcol-1];
            jac.add(C12, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // O16 row

    jac.set(O16, N, 0.0);

    jac.set(O16, H1, 0.0);

    scratch = screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*state.rho;
    jac.set(O16, He4, scratch);

    scratch = screened_rates(k_C12_He4_to_O16_reaclib)*Y(He4)*state.rho;
    jac.set(O16, C12, scratch);

    scratch = -screened_rates(k_O16_to_He4_C12_derived);
    jac.set(O16, O16, scratch);

    jac.set(O16, Ne20, 0.0);

    jac.set(O16, Na23, 0.0);

    jac.set(O16, Mg23, 0.0);

    jac.set(O16, Mg24, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        Real dscreen_ydot_dYe{};
        Real dscreen_ydot_dS2{};
        {
            const Real flux = screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*Y(He4)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_C12));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_C12));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const Real Z = zion[jcol-1];
            jac.add(O16, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // Ne20 row

    jac.set(Ne20, N, 0.0);

    jac.set(Ne20, H1, 0.0);

    scratch = -screened_rates(k_Ne20_He4_to_C12_C12_derived)*Y(Ne20)*state.rho
              - screened_rates(k_Ne20_He4_to_Mg24_reaclib)*Y(Ne20)*state.rho;
    jac.set(Ne20, He4, scratch);

    scratch = 1.0*screened_rates(k_C12_C12_to_He4_Ne20_reaclib)*Y(C12)*state.rho;
    jac.set(Ne20, C12, scratch);

    jac.set(Ne20, O16, 0.0);

    scratch = -screened_rates(k_Ne20_He4_to_C12_C12_derived)*Y(He4)*state.rho
              - screened_rates(k_Ne20_He4_to_Mg24_reaclib)*Y(He4)*state.rho;
    jac.set(Ne20, Ne20, scratch);

    jac.set(Ne20, Na23, 0.0);

    jac.set(Ne20, Mg23, 0.0);

    scratch = screened_rates(k_Mg24_to_He4_Ne20_derived);
    jac.set(Ne20, Mg24, scratch);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        Real dscreen_ydot_dYe{};
        Real dscreen_ydot_dS2{};
        {
            const Real flux = 0.5*screened_rates(k_C12_C12_to_He4_Ne20_reaclib)*std::pow(Y(C12), 2)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_C12_C12));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_C12_C12));
        }
        {
            const Real flux = -screened_rates(k_Ne20_He4_to_Mg24_reaclib)*Y(He4)*Y(Ne20)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_Ne20));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_Ne20));
        }
        {
            const Real flux = -screened_rates(k_Ne20_He4_to_C12_C12_derived)*Y(He4)*Y(Ne20)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_Ne20));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_Ne20));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const Real Z = zion[jcol-1];
            jac.add(Ne20, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // Na23 row

    jac.set(Na23, N, 0.0);

    scratch = -screened_rates(k_Na23_p_to_C12_C12_derived)*Y(Na23)*state.rho;
    jac.set(Na23, H1, scratch);

    jac.set(Na23, He4, 0.0);

    scratch = 1.0*screened_rates(k_C12_C12_to_p_Na23_reaclib)*Y(C12)*state.rho;
    jac.set(Na23, C12, scratch);

    jac.set(Na23, O16, 0.0);

    jac.set(Na23, Ne20, 0.0);

    scratch = -screened_rates(k_Na23_p_to_C12_C12_derived)*Y(H1)*state.rho;
    jac.set(Na23, Na23, scratch);

    jac.set(Na23, Mg23, 0.0);

    jac.set(Na23, Mg24, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        Real dscreen_ydot_dYe{};
        Real dscreen_ydot_dS2{};
        {
            const Real flux = 0.5*screened_rates(k_C12_C12_to_p_Na23_reaclib)*std::pow(Y(C12), 2)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_C12_C12));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_C12_C12));
        }
        {
            const Real flux = -screened_rates(k_Na23_p_to_C12_C12_derived)*Y(Na23)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_Na23));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_Na23));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const Real Z = zion[jcol-1];
            jac.add(Na23, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // Mg23 row

    scratch = -screened_rates(k_Mg23_n_to_Mg24_reaclib)*Y(Mg23)*state.rho;
    jac.set(Mg23, N, scratch);

    jac.set(Mg23, H1, 0.0);

    jac.set(Mg23, He4, 0.0);

    scratch = 1.0*screened_rates(k_C12_C12_to_n_Mg23_reaclib)*Y(C12)*state.rho;
    jac.set(Mg23, C12, scratch);

    jac.set(Mg23, O16, 0.0);

    jac.set(Mg23, Ne20, 0.0);

    jac.set(Mg23, Na23, 0.0);

    scratch = -screened_rates(k_Mg23_n_to_Mg24_reaclib)*Y(N)*state.rho;
    jac.set(Mg23, Mg23, scratch);

    scratch = screened_rates(k_Mg24_to_n_Mg23_derived);
    jac.set(Mg23, Mg24, scratch);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        Real dscreen_ydot_dYe{};
        Real dscreen_ydot_dS2{};
        {
            const Real flux = 0.5*screened_rates(k_C12_C12_to_n_Mg23_reaclib)*std::pow(Y(C12), 2)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_C12_C12));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_C12_C12));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const Real Z = zion[jcol-1];
            jac.add(Mg23, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // Mg24 row

    scratch = screened_rates(k_Mg23_n_to_Mg24_reaclib)*Y(Mg23)*state.rho;
    jac.set(Mg24, N, scratch);

    jac.set(Mg24, H1, 0.0);

    scratch = screened_rates(k_Ne20_He4_to_Mg24_reaclib)*Y(Ne20)*state.rho;
    jac.set(Mg24, He4, scratch);

    jac.set(Mg24, C12, 0.0);

    jac.set(Mg24, O16, 0.0);

    scratch = screened_rates(k_Ne20_He4_to_Mg24_reaclib)*Y(He4)*state.rho;
    jac.set(Mg24, Ne20, scratch);

    jac.set(Mg24, Na23, 0.0);

    scratch = screened_rates(k_Mg23_n_to_Mg24_reaclib)*Y(N)*state.rho;
    jac.set(Mg24, Mg23, scratch);

    scratch = -screened_rates(k_Mg24_to_He4_Ne20_derived)
              - screened_rates(k_Mg24_to_n_Mg23_derived);
    jac.set(Mg24, Mg24, scratch);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        Real dscreen_ydot_dYe{};
        Real dscreen_ydot_dS2{};
        {
            const Real flux = screened_rates(k_Ne20_He4_to_Mg24_reaclib)*Y(He4)*Y(Ne20)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_Ne20));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_Ne20));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const Real Z = zion[jcol-1];
            jac.add(Mg24, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif


    // add ∂λ_weak / ∂Y_e terms now
    // this uses ∂Y_e/∂Y_i = Z_i
    for (int irow = 1; irow <= NumSpec; ++irow) {
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            jac.set(irow, jcol, jac.get(irow, jcol) + rate_eval.dweak_ydot_dYe(irow) * zion[jcol-1]);
        }
    }

}



template<class MatrixType>
inline
void actual_jac(burn_t& state, MatrixType& jac)
{

    compute_ye(state);

    // Set molar abundances
    Array1D<Real, 1, NumSpec> Y;
    for (int i = 1; i <= NumSpec; ++i) {
        Y(i) = state.xn[i-1] * aion_inv[i-1];
    }


    jac.zero();

    rate_derivs_t rate_eval;

    constexpr int do_T_derivatives = 0;
    evaluate_rates<do_T_derivatives, rate_derivs_t>(state, rate_eval);

    // Species Jacobian elements with respect to other species

    jac_nuc(state, jac, Y, rate_eval);

}

#endif
