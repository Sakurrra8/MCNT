#pragma once
#include <cmath>
#include <stdexcept>

// First-event probabilities, not collision-conditional branching fractions.
struct CompetingFlight
{
    double cx = 0., ion = 0., survival = 1.;
    double tau_cx = 0., tau_ion = 0.;

    void advance(double nu_cx, double nu_ion, double seconds)
    {
        if (!std::isfinite(nu_cx) || !std::isfinite(nu_ion) ||
            !std::isfinite(seconds) || nu_cx < 0. || nu_ion < 0. || seconds < 0.)
            throw std::invalid_argument("Invalid competing-flight segment");
        const double rate = nu_cx + nu_ion;
        if (!std::isfinite(rate))
            throw std::invalid_argument("Competing-flight rate overflow");
        if (rate == 0. || seconds == 0.) return;
        const double removed = survival * -std::expm1(-rate * seconds);
        cx += removed * (nu_cx / rate);
        ion += removed * (nu_ion / rate);
        survival *= std::exp(-rate * seconds);
        tau_cx += nu_cx * seconds;
        tau_ion += nu_ion * seconds;
    }
};

struct CxFlightProbe
{
    CompetingFlight local, path;
    double birth_cx = 0., birth_ion = 0., plasma_seconds = 0.;
    void advance(double nu_cx, double nu_ion, double seconds, bool plasma)
    {
        path.advance(nu_cx, nu_ion, seconds);
        if (plasma)
        {
            local.advance(birth_cx, birth_ion, seconds);
            plasma_seconds += seconds;
        }
    }
};
