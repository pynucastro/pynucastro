#ifndef NET_RATE_TYPE_H
#define NET_RATE_TYPE_H

#include <concepts>

#include <actual_network.H>

struct rate_t {
    Array1D<Real, 1, Rates::NumRates>  screened_rates;
#ifdef SCREENING
    Array1D<Real, 1, Rates::NumScreenPairs>  log_screen;
#endif
    Real enuc_weak;
};

struct rate_derivs_t {
    Array1D<Real, 1, Rates::NumRates>  screened_rates;
    Array1D<Real, 1, Rates::NumRates>  dscreened_rates_dT;
#ifdef SCREENING
    Array1D<Real, 1, Rates::NumScreenPairs>  log_screen;
    Array1D<Real, 1, Rates::NumScreenPairs>  dlog_screen_dT;
    Array1D<Real, 1, Rates::NumScreenPairs>  dlog_screen_dYe;
    Array1D<Real, 1, Rates::NumScreenPairs>  dlog_screen_dS2;
#endif
    Array1D<Real, 1, NumSpec>  dweak_ydot_dYe;
    Real enuc_weak;
    Array1D<Real, 1, NumSpec> denuc_weak_dY;
    Real denuc_weak_dT;
    Real denuc_weak_dYe;
};


template <typename T>
concept RateEvaluation =
    std::same_as<T, rate_t> ||
    std::same_as<T, rate_derivs_t>;

#endif