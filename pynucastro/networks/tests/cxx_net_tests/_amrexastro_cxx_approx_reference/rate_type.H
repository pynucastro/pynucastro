#ifndef NET_RATE_TYPE_H
#define NET_RATE_TYPE_H

#include <concepts>

#include <actual_network.H>

struct rate_t {
    amrex::Array1D<amrex::Real, 1, Rates::NumRates>  screened_rates;
#ifdef SCREENING
    amrex::Array1D<amrex::Real, 1, Rates::NumScreenPairs>  log_screen;
#endif
    amrex::Real enuc_weak;
};

struct rate_derivs_t {
    amrex::Array1D<amrex::Real, 1, Rates::NumRates>  screened_rates;
    amrex::Array1D<amrex::Real, 1, Rates::NumRates>  dscreened_rates_dT;
#ifdef SCREENING
    amrex::Array1D<amrex::Real, 1, Rates::NumScreenPairs>  log_screen;
    amrex::Array1D<amrex::Real, 1, Rates::NumScreenPairs>  dlog_screen_dT;
    amrex::Array1D<amrex::Real, 1, Rates::NumScreenPairs>  dlog_screen_dYe;
    amrex::Array1D<amrex::Real, 1, Rates::NumScreenPairs>  dlog_screen_dS2;
#endif
    amrex::Array1D<amrex::Real, 1, NumSpec>  dweak_ydot_dYe;
    amrex::Real enuc_weak;
    amrex::Array1D<amrex::Real, 1, NumSpec> denuc_weak_dY;
    amrex::Real denuc_weak_dT;
    amrex::Real denuc_weak_dYe;
};


template <typename T>
concept RateEvaluation =
    std::same_as<T, rate_t> ||
    std::same_as<T, rate_derivs_t>;

#endif
