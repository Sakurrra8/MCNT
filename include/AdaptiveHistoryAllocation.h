#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

struct PilotHistoryMoments
{
    std::uint64_t count{0};
    double sum{0.0};
    double sum_sq{0.0};

    void add(double value)
    {
        ++count;
        sum += value;
        sum_sq += value * value;
    }

    double standardDeviation() const
    {
        return std::sqrt(sampleVariance());
    }

    double sampleVariance() const
    {
        if (count < 2)
            return 0.0;
        return std::max(
            0.0,
            (sum_sq - sum * sum / static_cast<double>(count)) /
                static_cast<double>(count - 1));
    }

    double varianceOfSum() const
    {
        return static_cast<double>(count) * sampleVariance();
    }
};

struct StratifiedEstimatorSummary
{
    double estimate{0.0};
    double variance{0.0};
    double standard_error{0.0};
    double ci95_low{0.0};
    double ci95_high{0.0};
};

inline StratifiedEstimatorSummary SummarizeStratifiedEstimator(
    const std::vector<PilotHistoryMoments> &strata)
{
    StratifiedEstimatorSummary summary;
    for (const PilotHistoryMoments &stratum : strata)
    {
        summary.estimate += stratum.sum;
        summary.variance += stratum.varianceOfSum();
    }
    summary.standard_error =
        std::sqrt(std::max(0.0, summary.variance));
    constexpr double normal95 = 1.959963984540054;
    summary.ci95_low =
        summary.estimate - normal95 * summary.standard_error;
    summary.ci95_high =
        summary.estimate + normal95 * summary.standard_error;
    return summary;
}

inline bool PilotNeedsExpansion(
    std::uint64_t objective_nonzero_histories,
    std::uint64_t high_energy_nonzero_histories,
    int minimum_nonzero_histories)
{
    const std::uint64_t minimum = static_cast<std::uint64_t>(
        std::max(0, minimum_nonzero_histories));
    return objective_nonzero_histories < minimum ||
           high_energy_nonzero_histories < minimum;
}

inline double PilotExpansionDeficit(
    std::uint64_t objective_nonzero_histories,
    std::uint64_t high_energy_nonzero_histories,
    int minimum_nonzero_histories)
{
    const std::uint64_t minimum = static_cast<std::uint64_t>(
        std::max(0, minimum_nonzero_histories));
    const std::uint64_t objective_deficit =
        objective_nonzero_histories < minimum
            ? minimum - objective_nonzero_histories
            : 0;
    const std::uint64_t high_energy_deficit =
        high_energy_nonzero_histories < minimum
            ? minimum - high_energy_nonzero_histories
            : 0;
    return static_cast<double>(
        std::max(objective_deficit, high_energy_deficit));
}

inline double ApplyPilotVarianceFloor(
    double measured_sigma, bool under_resolved, double variance_floor)
{
    if (!under_resolved)
        return std::max(0.0, measured_sigma);
    return std::max(
        std::max(0.0, measured_sigma),
        std::max(0.0, variance_floor));
}

inline double SelectPilotAllocationSigma(
    double objective_sigma, double high_energy_proxy_sigma,
    bool under_resolved, double variance_floor)
{
    const double measured_or_proxy =
        under_resolved
            ? std::max(objective_sigma, high_energy_proxy_sigma)
            : objective_sigma;
    return ApplyPilotVarianceFloor(
        measured_or_proxy, under_resolved, variance_floor);
}

inline std::size_t CountActiveStrata(
    const std::vector<double> &source_strength)
{
    return static_cast<std::size_t>(std::count_if(
        source_strength.begin(), source_strength.end(),
        [](double strength)
        { return strength > 0.0; }));
}

inline bool CanAllocateOnePerActiveStratum(
    const std::vector<double> &source_strength,
    int total_histories)
{
    return total_histories >= 0 &&
           static_cast<std::size_t>(total_histories) >=
               CountActiveStrata(source_strength);
}

inline double WilsonLowerProbability(
    std::uint64_t successes, std::uint64_t trials,
    double one_sided_normal_quantile)
{
    if (trials == 0 || successes == 0)
        return 0.0;
    const double n = static_cast<double>(trials);
    const double p = std::min(
        1.0, static_cast<double>(successes) / n);
    const double z = std::max(0.0, one_sided_normal_quantile);
    const double z_sq = z * z;
    const double denominator = 1.0 + z_sq / n;
    const double center = p + z_sq / (2.0 * n);
    const double margin = z * std::sqrt(
        (p * (1.0 - p) + z_sq / (4.0 * n)) / n);
    return std::clamp(
        (center - margin) / denominator, 0.0, 1.0);
}

inline double BinomialProbabilityBelow(
    int required_successes, int histories,
    double success_probability)
{
    if (required_successes <= 0)
        return 0.0;
    if (histories < required_successes)
        return 1.0;
    const double p = std::clamp(success_probability, 0.0, 1.0);
    if (!(p > 0.0))
        return 1.0;
    if (p >= 1.0)
        return 0.0;

    const double q = 1.0 - p;
    double term = std::pow(q, histories);
    double cumulative = term;
    for (int successes = 1; successes < required_successes; ++successes)
    {
        term *=
            (static_cast<double>(histories - successes + 1) /
             static_cast<double>(successes)) *
            (p / q);
        cumulative += term;
    }
    return std::clamp(cumulative, 0.0, 1.0);
}

inline int ProductionSupportHistoryFloor(
    std::uint64_t pilot_histories,
    std::uint64_t pilot_nonzero_histories,
    int required_nonzero_histories, int base_minimum,
    int maximum_histories,
    double pilot_one_sided_normal_quantile,
    double production_support_confidence)
{
    const int minimum = std::max(
        std::max(1, base_minimum), required_nonzero_histories);
    const int maximum = std::max(0, maximum_histories);
    if (minimum > maximum)
        return maximum == std::numeric_limits<int>::max()
                   ? maximum
                   : maximum + 1;
    if (required_nonzero_histories <= 0)
        return minimum;

    const double lower_probability = WilsonLowerProbability(
        pilot_nonzero_histories, pilot_histories,
        pilot_one_sided_normal_quantile);
    if (!(lower_probability > 0.0))
        return maximum == std::numeric_limits<int>::max()
                   ? maximum
                   : maximum + 1;
    const double allowed_failure =
        1.0 - std::clamp(production_support_confidence, 0.0, 1.0);
    const auto is_supported = [&](int histories)
    {
        return BinomialProbabilityBelow(
                   required_nonzero_histories, histories,
                   lower_probability) <= allowed_failure;
    };
    if (is_supported(minimum))
        return minimum;
    if (!is_supported(maximum))
        return maximum == std::numeric_limits<int>::max()
                   ? maximum
                   : maximum + 1;

    int low = minimum;
    int high = maximum;
    while (low + 1 < high)
    {
        const int middle = low + (high - low) / 2;
        if (is_supported(middle))
            high = middle;
        else
            low = middle;
    }
    return high;
}

inline std::vector<int> AllocateStratifiedHistories(
    const std::vector<double> &source_strength,
    const std::vector<double> &standard_deviation,
    int total_histories,
    const std::vector<int> &minimum_per_stratum,
    bool optimized)
{
    const std::size_t count = source_strength.size();
    std::vector<int> allocation(count, 0);
    if (count == 0)
        return allocation;

    std::vector<std::size_t> active;
    for (std::size_t stratum = 0; stratum < count; ++stratum)
        if (source_strength[stratum] > 0.0)
            active.push_back(stratum);
    if (active.empty())
        return allocation;
    if (!CanAllocateOnePerActiveStratum(
            source_strength, total_histories))
        throw std::invalid_argument(
            "history budget is smaller than the number of active strata");

    int required = 0;
    for (std::size_t stratum : active)
    {
        allocation[stratum] = std::max(
            1,
            stratum < minimum_per_stratum.size()
                ? minimum_per_stratum[stratum]
                : 1);
        if (allocation[stratum] > total_histories - required)
            throw std::invalid_argument(
                "history budget is smaller than the stratum minima");
        required += allocation[stratum];
    }
    int remaining = total_histories - required;

    std::vector<double> weights(count, 0.0);
    double weight_sum = 0.0;
    for (std::size_t stratum : active)
    {
        const double sigma =
            stratum < standard_deviation.size()
                ? std::max(0.0, standard_deviation[stratum])
                : 0.0;
        weights[stratum] =
            optimized ? source_strength[stratum] * sigma
                      : source_strength[stratum];
        weight_sum += weights[stratum];
    }
    if (!(weight_sum > 0.0))
    {
        weight_sum = 0.0;
        for (std::size_t stratum : active)
        {
            weights[stratum] = source_strength[stratum];
            weight_sum += weights[stratum];
        }
    }

    struct Fractional
    {
        std::size_t stratum{0};
        double remainder{0.0};
    };
    std::vector<Fractional> fractional;
    fractional.reserve(active.size());
    int assigned = 0;
    for (std::size_t stratum : active)
    {
        const double exact = remaining * weights[stratum] / weight_sum;
        const int whole = static_cast<int>(std::floor(exact));
        allocation[stratum] += whole;
        assigned += whole;
        fractional.push_back({stratum, exact - whole});
    }
    std::sort(fractional.begin(), fractional.end(),
              [&](const Fractional &left, const Fractional &right)
              {
                  if (left.remainder != right.remainder)
                      return left.remainder > right.remainder;
                  return source_strength[left.stratum] >
                         source_strength[right.stratum];
              });
    for (int extra = 0; extra < remaining - assigned; ++extra)
        ++allocation[fractional[extra % fractional.size()].stratum];
    return allocation;
}

inline std::vector<int> AllocateStratifiedHistories(
    const std::vector<double> &source_strength,
    const std::vector<double> &standard_deviation,
    int total_histories, int minimum_per_active_stratum,
    bool optimized)
{
    return AllocateStratifiedHistories(
        source_strength, standard_deviation, total_histories,
        std::vector<int>(
            source_strength.size(),
            std::max(1, minimum_per_active_stratum)),
        optimized);
}
