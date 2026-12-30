#pragma once
#include "EIRENE.h"
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>

// Resonant D + D+ kernel at the same relative speed as HYDHEL H.1 3.1.8.
class DCxReactionKernel
{
    EIRENE sigma_{1, 2107, "hydhel"};
    double envelope_ = 0.;

    static long double binomial(int n, int k)
    {
        long double result = 1.;
        for (int i = 1; i <= k; ++i) result *= (n-i+1.L)/i;
        return result;
    }

    static long double segmentUpper(const std::array<long double,9> &c,
                                    long double left, long double right)
    {
        const long double mid = (left+right)/2., radius = (right-left)/2.;
        long double upper = 0.;
        // Exact polynomial Taylor expansion; absolute nonconstant terms bound
        // the whole interval, not just sampled points on an energy grid.
        for (int j = 0; j < 9; ++j)
        {
            long double term = 0.;
            for (int k = j; k < 9; ++k)
                term += c[k]*binomial(k,j)*std::pow(mid,k-j);
            upper += j == 0 ? term : std::abs(term)*std::pow(radius,j);
        }
        return upper;
    }

    long double tailUpper(int start, long double endpoint, bool left)
    {
        const long double c0 = sigma_.data(start), c1 = sigma_.data(start+1)+.5L;
        const long double c2 = sigma_.data(start+2);
        if (c2 > 0. || (c2 == 0. && (left ? c1 < 0. : c1 > 0.)))
            throw std::runtime_error("Unbounded sigma*g tail: cannot rejection sample");
        long double x = endpoint;
        if (c2 < 0.)
        {
            const long double vertex = -c1/(2*c2);
            x = left ? std::min(x,vertex) : std::max(x,vertex);
        }
        return c0+c1*x+c2*x*x;
    }

public:
    DCxReactionKernel()
    {
        if (std::abs(sigma_.data(0)+32.74123792568) > 1.e-10 ||
            sigma_.data(15) != .1 || sigma_.data(16) != 5.e5)
            throw std::runtime_error("HYDHEL H.1 3.1.8 table location changed");
        std::array<long double,9> c;
        for (int i = 0; i < 9; ++i) c[i] = sigma_.data(i);
        c[1] += .5L;
        const long double left = std::log(sigma_.data(15)), right = std::log(sigma_.data(16));
        long double upper = std::max(tailUpper(9,left,true),tailUpper(12,right,false));
        for (int i = 0; i < 1024; ++i)
            upper = std::max(upper,segmentUpper(c,left+(right-left)*i/1024.,
                                                 left+(right-left)*(i+1)/1024.));
        // sigma in cm^2 and v=sqrt(4*qe*E_H_lab/Dmass). Round upward with padding.
        envelope_ = static_cast<double>(std::exp(upper)*std::sqrt(4.L*qe/Dmass)/1.e4L)*1.0000001;
        if (!std::isfinite(envelope_) || envelope_ <= 0.)
            throw std::runtime_error("Invalid CX rejection envelope");
    }

    double value(double relative_speed)
    {
        if (!std::isfinite(relative_speed) || relative_speed < 0.)
            throw std::invalid_argument("Invalid CX relative speed");
        if (relative_speed == 0.) return 0.;
        const double energy = Dmass/(4.*qe)*relative_speed*relative_speed;
        if (!std::isfinite(energy)) throw std::overflow_error("CX relative energy overflow");
        return sigma_.cal(0.,energy)*relative_speed;
    }
    double envelope() const { return envelope_; }
};

struct CxPartnerSample
{
    std::array<double,3> velocity;
    std::uint64_t proposals;
};

template<class Proposal, class Uniform>
CxPartnerSample sampleDCxPartner(DCxReactionKernel &kernel,
                                const std::array<double,3> &incoming,
                                Proposal proposal, Uniform uniform,
                                std::uint64_t limit = 1000000)
{
    for (std::uint64_t attempt = 1; attempt <= limit; ++attempt)
    {
        const auto velocity = proposal();
        const double relative = std::hypot(std::hypot(velocity[0]-incoming[0],
            velocity[1]-incoming[1]),velocity[2]-incoming[2]);
        const double k = kernel.value(relative);
        if (!std::isfinite(k) || k < 0. || k > kernel.envelope())
            throw std::runtime_error("CX envelope violation; no biased fallback allowed");
        const double draw = uniform();
        if (!(draw >= 0. && draw < 1.)) throw std::invalid_argument("Invalid CX acceptance variate");
        if (k > draw*kernel.envelope()) return {velocity,attempt};
    }
    throw std::runtime_error("CX rejection limit exceeded; sample not replaced by Maxwell");
}
