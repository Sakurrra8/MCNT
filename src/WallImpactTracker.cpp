#include "WallImpactTracker.h"
#include <cmath>
#include <cassert>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <cstdint>
#include <functional>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <H5Cpp.h>

namespace
{
    constexpr double PI = 3.14159265358979323846;
    constexpr int SamplingSourceStride = 1000;

    const char *wallObjectiveName(WallMCObjective objective)
    {
        switch (objective)
        {
        case WallMCObjective::WSputterPhysicalWall:
            return "W_sputter_physical_wall";
        case WallMCObjective::PhysicalWallFlux:
            return "physical_wall_flux";
        case WallMCObjective::TotalSurfaceFlux:
            return "total_surface_flux";
        }
        return "unknown";
    }

    const char *wallObjectiveUnits(WallMCObjective objective)
    {
        return objective == WallMCObjective::WSputterPhysicalWall
                   ? "W_atoms_s-1"
                   : "particles_s-1";
    }

    template <typename Map>
    void addMap(Map &destination, const Map &source)
    {
        for (const auto &entry : source)
            destination[entry.first] += entry.second;
    }

    H5::DSetCreatPropList compressed1DProperties(
        std::size_t rows, int chunk_rows, int compression_level)
    {
        H5::DSetCreatPropList properties;
        const hsize_t chunk[1] = {
            static_cast<hsize_t>(std::max<std::size_t>(
                1, std::min<std::size_t>(rows, static_cast<std::size_t>(chunk_rows))))};
        properties.setChunk(1, chunk);
        if (compression_level > 0)
            properties.setDeflate(static_cast<unsigned int>(compression_level));
        return properties;
    }

    template <typename T>
    void writeCompressed1D(H5::Group &group, const std::string &name,
                           const std::vector<T> &values,
                           const H5::PredType &type,
                           int chunk_rows, int compression_level)
    {
        if (values.empty())
            return;
        const hsize_t dims[1] = {static_cast<hsize_t>(values.size())};
        H5::DataSpace space(1, dims);
        H5::DSetCreatPropList properties =
            compressed1DProperties(values.size(), chunk_rows, compression_level);
        H5::DataSet dataset =
            group.createDataSet(name, type, space, properties);
        dataset.write(values.data(), type);
    }

    void writeCountAttribute(H5::Group &group, const char *name,
                             std::uint64_t value)
    {
        H5::DataSpace scalar_space(H5S_SCALAR);
        group.createAttribute(name, H5::PredType::NATIVE_UINT64, scalar_space)
            .write(H5::PredType::NATIVE_UINT64, &value);
    }

    void writeStringAttribute(H5::Group &group, const char *name,
                              const std::string &value)
    {
        const std::size_t length = std::max<std::size_t>(1, value.size() + 1);
        H5::StrType type(H5::PredType::C_S1, length);
        H5::DataSpace scalar_space(H5S_SCALAR);
        H5::Attribute attribute =
            group.createAttribute(name, type, scalar_space);
        attribute.write(type, value.c_str());
    }
}

std::size_t WallImpactTracker::LabeledBinKeyHash::operator()(
    const LabeledBinKey &key) const
{
    const std::size_t h1 = std::hash<int>{}(key.label);
    const std::size_t h2 = std::hash<std::uint64_t>{}(key.bin);
    return h1 ^ (h2 + 0x9e3779b9U + (h1 << 6U) + (h1 >> 2U));
}

std::size_t WallImpactTracker::BinPairKeyHash::operator()(
    const BinPairKey &key) const
{
    const std::size_t h1 = std::hash<std::uint64_t>{}(key.first);
    const std::size_t h2 = std::hash<std::uint64_t>{}(key.second);
    return h1 ^ (h2 + 0x9e3779b9U + (h1 << 6U) + (h1 >> 2U));
}

// ② 一步到位构造（可选）
WallImpactTracker::WallImpactTracker(int nWall,
                                     int nEbin, double E_min, double E_max,
                                     int nAbin, double mu_min, double mu_max)
{
    init(nWall, nEbin, E_min, E_max, nAbin, mu_min, mu_max);
}

// ③ 延迟初始化
bool WallImpactTracker::init(int nWall,
                             int nEbin, double E_min, double E_max,
                             int nAbin, double mu_min, double mu_max)
{
    if (nWall <= 0 || nEbin <= 0 || nAbin <= 0 || !(E_max > E_min) || !(mu_max > mu_min))
    {
        std::cerr << "[WallImpactTracker] bad init args\n";
        return false;
    }
    NWALL_ = nWall;
    NBIN_E_ = nEbin;
    NBIN_MU_ = nAbin;
    E_MIN_ = E_min;
    E_MAX_ = E_max;
    MU_MIN_ = mu_min;
    MU_MAX_ = mu_max;

    energyHist_.assign(NWALL_, std::vector<double>(NBIN_E_, 0.0));
    angleHist_.assign(NWALL_, std::vector<double>(NBIN_MU_, 0.0));
    totalFlux_.assign(NWALL_, 0.0);
    sputterEnergyHist_.assign(NWALL_, std::vector<double>(NBIN_E_, 0.0));
    sputterAngleHist_.assign(NWALL_, std::vector<double>(NBIN_MU_, 0.0));
    totalSputter_.assign(NWALL_, 0.0);
    flux3D_.clear();
    flux3DByPrimarySource_.clear();
    flux3DByLastCxSource_.clear();
    flux3DBySamplingStratum_.clear();
    current_history_bins_.clear();
    historySumSq_.clear();
    historyCrossProduct_.clear();
    historyCountByPrimarySource_.clear();
    historySumSqByPrimarySource_.clear();
    historyCrossProductByPrimarySource_.clear();
    objectiveMomentsBySamplingStratum_.clear();
    historyBinScores_.clear();
    events_.clear();
    history_active_ = false;
    current_history_id_ = 0;
    current_primary_source_ = 0;
    current_primary_species_ = 0;
    current_sampling_stratum_ = 0;
    history_count_ = 0;
    last_history_score_ = 0.0;
    current_history_objective_score_ = 0.0;
    current_history_high_energy_score_ = 0.0;
    current_history_objective_event_count_ = 0;
    current_history_high_energy_event_count_ = 0;
    last_history_high_energy_score_ = 0.0;
    last_history_objective_event_count_ = 0;
    last_history_high_energy_event_count_ = 0;
    physicalWallCount_ = nWall;
    targetCount_ = 0;
    surfaceMetadata_.assign(
        static_cast<std::size_t>(nWall), WallSurfaceMetadata{});
    for (int wall = 0; wall < nWall; ++wall)
        surfaceMetadata_[static_cast<std::size_t>(wall)].surface_index = wall;

    inited_ = true;
    return true;
}

void WallImpactTracker::setSurfaceCounts(int physicalWallCount, int targetCount)
{
    physicalWallCount_ = std::max(0, physicalWallCount);
    targetCount_ = std::max(0, targetCount);
}

void WallImpactTracker::setSurfaceMetadata(
    const std::vector<WallSurfaceMetadata> &metadata)
{
    if (static_cast<int>(metadata.size()) != NWALL_)
        throw std::invalid_argument(
            "WallImpactTracker surface metadata size does not match NWALL");
    surfaceMetadata_ = metadata;
}

void WallImpactTracker::setOutputOptions(
    WallH5OutputLevel level, int chunk_rows, int compression_level)
{
    outputLevel_ = level;
    chunkRows_ = std::max(1, chunk_rows);
    compressionLevel_ = std::max(0, std::min(9, compression_level));
}

void WallImpactTracker::setMCObjective(
    WallMCObjective objective, double high_energy_threshold_eV,
    int minimum_nonzero_histories)
{
    mcObjective_ = objective;
    highEnergyThresholdEV_ =
        std::max(0.0, high_energy_threshold_eV);
    minimumNonzeroHistories_ =
        objective == WallMCObjective::WSputterPhysicalWall
            ? std::max(1, minimum_nonzero_histories)
            : std::max(0, minimum_nonzero_histories);
}

void WallImpactTracker::setRunMetadata(
    const WallRunMetadata &metadata)
{
    runMetadata_ = metadata;
}

void WallImpactTracker::beginHistory(
    std::uint64_t history_id, int primary_source, int primary_species)
{
    if (history_active_)
        throw std::logic_error(
            "WallImpactTracker::beginHistory called before endHistory");
    history_active_ = true;
    current_history_id_ = history_id;
    current_primary_source_ = primary_source;
    current_primary_species_ = primary_species;
    current_sampling_stratum_ =
        primary_species * SamplingSourceStride + primary_source;
    current_history_bins_.clear();
    current_history_objective_score_ = 0.0;
    current_history_high_energy_score_ = 0.0;
    current_history_objective_event_count_ = 0;
    current_history_high_energy_event_count_ = 0;
}

void WallImpactTracker::endHistory()
{
    if (!history_active_)
        return;

    ++history_count_;
    ++historyCountByPrimarySource_[current_sampling_stratum_];
    if (outputLevel_ != WallH5OutputLevel::Minimal)
    {
        std::vector<std::pair<std::uint64_t, double>> nonzero;
        nonzero.reserve(current_history_bins_.size());
        for (const auto &entry : current_history_bins_)
        {
            if (entry.second == 0.0)
                continue;
            historySumSq_[entry.first] += entry.second * entry.second;
            historySumSqByPrimarySource_[
                LabeledBinKey{current_sampling_stratum_, entry.first}] +=
                entry.second * entry.second;
            nonzero.push_back(entry);
        }
        std::sort(nonzero.begin(), nonzero.end(),
                  [](const auto &left, const auto &right)
                  { return left.first < right.first; });
        for (std::size_t i = 0; i < nonzero.size(); ++i)
        {
            historyBinScores_.push_back(
                {current_history_id_, current_sampling_stratum_,
                 nonzero[i].first, nonzero[i].second});
            for (std::size_t j = i; j < nonzero.size(); ++j)
            {
                historyCrossProduct_[
                    BinPairKey{nonzero[i].first, nonzero[j].first}] +=
                    nonzero[i].second * nonzero[j].second;
                historyCrossProductByPrimarySource_[current_sampling_stratum_][
                    BinPairKey{nonzero[i].first, nonzero[j].first}] +=
                    nonzero[i].second * nonzero[j].second;
            }
        }
    }

    RunningMoments &moments =
        objectiveMomentsBySamplingStratum_[current_sampling_stratum_];
    ++moments.count;
    if (current_history_objective_score_ > 0.0)
        ++moments.nonzero_count;
    moments.sum += current_history_objective_score_;
    moments.sum_sq += current_history_objective_score_ *
                      current_history_objective_score_;
    last_history_score_ = current_history_objective_score_;
    last_history_high_energy_score_ =
        current_history_high_energy_score_;
    last_history_objective_event_count_ =
        current_history_objective_event_count_;
    last_history_high_energy_event_count_ =
        current_history_high_energy_event_count_;

    history_active_ = false;
    current_history_bins_.clear();
}

// ④ 变更墙段数（可保留已有统计）
bool WallImpactTracker::resizeWalls(int nWall, bool preserve)
{
    if (!inited_)
        return init(nWall, NBIN_E_, E_MIN_, E_MAX_, NBIN_MU_, MU_MIN_, MU_MAX_);
    if (nWall <= 0)
    {
        std::cerr << "[WallImpactTracker] resizeWalls: nWall<=0\n";
        return false;
    }
    if (!preserve)
    {
        return init(nWall, NBIN_E_, E_MIN_, E_MAX_, NBIN_MU_, MU_MIN_, MU_MAX_);
    }
    // preserve=true: 扩/缩容并拷贝交集部分
    std::vector<std::vector<double>> eh(nWall, std::vector<double>(NBIN_E_, 0.0));
    std::vector<std::vector<double>> ah(nWall, std::vector<double>(NBIN_MU_, 0.0));
    std::vector<double> tf(nWall, 0.0);
    std::vector<std::vector<double>> seh(nWall, std::vector<double>(NBIN_E_, 0.0));
    std::vector<std::vector<double>> sah(nWall, std::vector<double>(NBIN_MU_, 0.0));
    std::vector<double> ts(nWall, 0.0);

    const int copyW = std::min(NWALL_, nWall);
    for (int w = 0; w < copyW; ++w)
    {
        std::copy(energyHist_[w].begin(), energyHist_[w].end(), eh[w].begin());
        std::copy(angleHist_[w].begin(), angleHist_[w].end(), ah[w].begin());
        std::copy(sputterEnergyHist_[w].begin(), sputterEnergyHist_[w].end(), seh[w].begin());
        std::copy(sputterAngleHist_[w].begin(), sputterAngleHist_[w].end(), sah[w].begin());
        tf[w] = totalFlux_[w];
        ts[w] = totalSputter_[w];
    }
    energyHist_.swap(eh);
    angleHist_.swap(ah);
    sputterEnergyHist_.swap(seh);
    sputterAngleHist_.swap(sah);
    totalFlux_.swap(tf);
    totalSputter_.swap(ts);
    NWALL_ = nWall;
    auto invalid_bin = [this](std::uint64_t key)
    {
        int wall = -1, energy = -1, mu = -1;
        decodeBinKey(key, wall, energy, mu);
        return wall < 0 || wall >= NWALL_;
    };
    for (auto it = flux3D_.begin(); it != flux3D_.end();)
        it = invalid_bin(it->first) ? flux3D_.erase(it) : std::next(it);
    for (auto it = flux3DByPrimarySource_.begin();
         it != flux3DByPrimarySource_.end();)
        it = invalid_bin(it->first.bin)
                 ? flux3DByPrimarySource_.erase(it)
                 : std::next(it);
    for (auto it = flux3DByLastCxSource_.begin();
         it != flux3DByLastCxSource_.end();)
        it = invalid_bin(it->first.bin)
                 ? flux3DByLastCxSource_.erase(it)
                 : std::next(it);
    for (auto it = flux3DBySamplingStratum_.begin();
         it != flux3DBySamplingStratum_.end();)
        it = invalid_bin(it->first.bin)
                 ? flux3DBySamplingStratum_.erase(it)
                 : std::next(it);
    events_.erase(
        std::remove_if(events_.begin(), events_.end(),
                       [this](const WallImpactEvent &event)
                       { return event.wall_id < 0 || event.wall_id >= NWALL_; }),
        events_.end());
    return true;
}

// ⑤ 清零
void WallImpactTracker::zero()
{
    if (!inited_)
        return;
    for (int w = 0; w < NWALL_; ++w)
    {
        std::fill(energyHist_[w].begin(), energyHist_[w].end(), 0.0);
        std::fill(angleHist_[w].begin(), angleHist_[w].end(), 0.0);
        std::fill(sputterEnergyHist_[w].begin(), sputterEnergyHist_[w].end(), 0.0);
        std::fill(sputterAngleHist_[w].begin(), sputterAngleHist_[w].end(), 0.0);
    }
    std::fill(totalFlux_.begin(), totalFlux_.end(), 0.0);
    std::fill(totalSputter_.begin(), totalSputter_.end(), 0.0);
    flux3D_.clear();
    flux3DByPrimarySource_.clear();
    flux3DByLastCxSource_.clear();
    flux3DBySamplingStratum_.clear();
    current_history_bins_.clear();
    historySumSq_.clear();
    historyCrossProduct_.clear();
    historyCountByPrimarySource_.clear();
    historySumSqByPrimarySource_.clear();
    historyCrossProductByPrimarySource_.clear();
    objectiveMomentsBySamplingStratum_.clear();
    historyBinScores_.clear();
    events_.clear();
    history_active_ = false;
    current_history_id_ = 0;
    current_primary_source_ = 0;
    current_primary_species_ = 0;
    current_sampling_stratum_ = 0;
    history_count_ = 0;
    last_history_score_ = 0.0;
    current_history_objective_score_ = 0.0;
    current_history_high_energy_score_ = 0.0;
    current_history_objective_event_count_ = 0;
    current_history_high_energy_event_count_ = 0;
    last_history_high_energy_score_ = 0.0;
    last_history_objective_event_count_ = 0;
    last_history_high_energy_event_count_ = 0;
}

// ====== 统计 ======
void WallImpactTracker::accumulate(int wall_id, double E, double mu, double weight)
{
    WallImpactEvent event;
    event.wall_id = wall_id;
    event.surface_index = wall_id;
    event.energy_eV = E;
    event.mu = mu;
    event.weight = weight;
    event.primary_source = current_primary_source_;
    event.history_id = current_history_id_;
    accumulate(event);
}

void WallImpactTracker::accumulate(const WallImpactEvent &input)
{
    if (!inited_)
        return;
    if (input.wall_id < 0 || input.wall_id >= NWALL_)
        return;
    if (!std::isfinite(input.energy_eV) || !std::isfinite(input.mu) ||
        !std::isfinite(input.weight) || input.weight == 0.0)
        return;
    if (input.energy_eV < E_MIN_)
        return;
    if (input.mu < MU_MIN_ || input.mu > MU_MAX_)
        return;

    WallImpactEvent event = input;
    if (event.history_id == 0 && history_active_)
        event.history_id = current_history_id_;
    if (event.primary_source == 0 && history_active_)
        event.primary_source = current_primary_source_;
    if (event.primary_species == 0 && history_active_)
        event.primary_species = current_primary_species_;

    const int ebin = getEnergyBin(event.energy_eV);
    const int abin = getAngleBin(event.mu);
    const std::uint64_t key = binKey(event.wall_id, ebin, abin);

    flux3D_[key] += event.weight;
    if (outputLevel_ != WallH5OutputLevel::Minimal)
    {
        flux3DByPrimarySource_[
            LabeledBinKey{event.primary_source, key}] += event.weight;
        flux3DByLastCxSource_[
            LabeledBinKey{event.last_cx_source, key}] += event.weight;
    }
    if (history_active_)
    {
        if (outputLevel_ != WallH5OutputLevel::Minimal)
            flux3DBySamplingStratum_[
                LabeledBinKey{current_sampling_stratum_, key}] += event.weight;
        const double objective = objectiveContribution(event);
        current_history_objective_score_ += objective;
        if (objective > 0.0)
            ++current_history_objective_event_count_;
        if (event.wall_id < physicalWallCount_ &&
            event.energy_eV >= highEnergyThresholdEV_)
        {
            current_history_high_energy_score_ += event.weight;
            ++current_history_high_energy_event_count_;
        }
    }
    energyHist_[event.wall_id][ebin] += event.weight;
    angleHist_[event.wall_id][abin] += event.weight;
    totalFlux_[event.wall_id] += event.weight;

    if (history_active_ &&
        outputLevel_ != WallH5OutputLevel::Minimal)
        current_history_bins_[key] += event.weight;
    if (outputLevel_ == WallH5OutputLevel::Full)
        events_.push_back(event);

    if (hasYield_)
    {
        const double mu_c = std::max(-1.0, std::min(1.0, event.mu));
        const double theta_deg = std::acos(mu_c) * 180.0 / PI;
        double Y = interpYield(event.energy_eV, theta_deg);
        if (Y < 0.0)
            Y = 0.0;
        const double sput = event.weight * Y;
        sputterEnergyHist_[event.wall_id][ebin] += sput;
        sputterAngleHist_[event.wall_id][abin] += sput;
        totalSputter_[event.wall_id] += sput;
    }
}

double WallImpactTracker::objectiveContribution(
    const WallImpactEvent &event) const
{
    if (mcObjective_ == WallMCObjective::TotalSurfaceFlux)
        return event.weight;
    if (mcObjective_ == WallMCObjective::PhysicalWallFlux)
        return event.wall_id >= 0 && event.wall_id < physicalWallCount_
                   ? event.weight
                   : 0.0;
    if (event.wall_id < 0 || event.wall_id >= physicalWallCount_ ||
        !hasYield_)
        return 0.0;
    const double theta_degrees =
        std::acos(std::max(-1.0, std::min(1.0, event.mu))) *
        180.0 / PI;
    return event.weight *
           interpYield(event.energy_eV, theta_degrees);
}

double WallImpactTracker::objectiveTotal() const
{
    double total = 0.0;
    for (const auto &entry : objectiveMomentsBySamplingStratum_)
        total += entry.second.sum;
    return total;
}

double WallImpactTracker::stratifiedObjectiveVarianceOfSum() const
{
    double variance = 0.0;
    for (const auto &entry : objectiveMomentsBySamplingStratum_)
    {
        const RunningMoments &moments = entry.second;
        if (moments.count < 2)
            continue;
        const double sample_variance =
            std::max(
                0.0,
                (moments.sum_sq -
                 moments.sum * moments.sum /
                     static_cast<double>(moments.count)) /
                    static_cast<double>(moments.count - 1));
        variance +=
            static_cast<double>(moments.count) * sample_variance;
    }
    return variance;
}

WallQoiSummary WallImpactTracker::qoiSummary() const
{
    WallQoiSummary summary;
    summary.estimate = objectiveTotal();
    summary.variance_of_sum =
        stratifiedObjectiveVarianceOfSum();
    if (objectiveMomentsBySamplingStratum_.empty())
        ++summary.under_resolved_strata;
    // A stratum that contributes essentially nothing to the objective (e.g. PFR-born neutrals,
    // which reach no first-wall W) cannot reach the nonzero-history minimum however long it
    // runs. It stays counted as under-resolved, but as long as every such stratum is below
    // kNegligibleObjectiveShare of the total it does not invalidate the total interval.
    constexpr double kNegligibleObjectiveShare = 1.e-3;
    // and only after the stratum has actually been sampled: few histories mean no information,
    // not a small contribution.
    constexpr std::uint64_t kNegligibleMinimumHistories = 10000;
    bool has_significant_under_resolved = false;
    for (const auto &entry : objectiveMomentsBySamplingStratum_)
    {
        if (entry.second.count < 2 ||
            entry.second.nonzero_count <
            static_cast<std::uint64_t>(minimumNonzeroHistories_))
        {
            ++summary.under_resolved_strata;
            if (entry.second.count < kNegligibleMinimumHistories ||
                !(std::abs(entry.second.sum) <=
                  kNegligibleObjectiveShare * std::abs(summary.estimate)))
                has_significant_under_resolved = true;
        }
    }
    summary.negligible_under_resolved_strata =
        summary.under_resolved_strata > 0 && !has_significant_under_resolved &&
        std::abs(summary.estimate) > 0.;
    summary.uncertainty_is_valid =
        summary.under_resolved_strata == 0 ||
        summary.negligible_under_resolved_strata;
    // The interval is always reported from the stratified variance; uncertainty_is_valid (and
    // the under_resolved status written with it) says whether it can be read as resolved.
    summary.standard_error =
        std::sqrt(std::max(0.0, summary.variance_of_sum));
    summary.ci95_low =
        summary.estimate -
        1.959963984540054 * summary.standard_error;
    summary.ci95_high =
        summary.estimate +
        1.959963984540054 * summary.standard_error;
    return summary;
}

double WallImpactTracker::maxYield() const
{
    return Y_table_.empty()
               ? 0.0
               : *std::max_element(Y_table_.begin(), Y_table_.end());
}

int WallImpactTracker::getEnergyBin(double E) const
{
    int bin = static_cast<int>((E - E_MIN_) / (E_MAX_ - E_MIN_) * NBIN_E_);
    return std::min(std::max(bin, 0), NBIN_E_ - 1);
}
int WallImpactTracker::getAngleBin(double mu) const
{
    int bin = static_cast<int>((mu - MU_MIN_) / (MU_MAX_ - MU_MIN_) * NBIN_MU_);
    return std::min(std::max(bin, 0), NBIN_MU_ - 1);
}

std::uint64_t WallImpactTracker::binKey(
    int wall_id, int energy_bin, int mu_bin) const
{
    return (static_cast<std::uint64_t>(wall_id) *
                static_cast<std::uint64_t>(NBIN_E_) +
            static_cast<std::uint64_t>(energy_bin)) *
               static_cast<std::uint64_t>(NBIN_MU_) +
           static_cast<std::uint64_t>(mu_bin);
}

void WallImpactTracker::decodeBinKey(
    std::uint64_t key, int &wall_id, int &energy_bin, int &mu_bin) const
{
    mu_bin = static_cast<int>(key % static_cast<std::uint64_t>(NBIN_MU_));
    key /= static_cast<std::uint64_t>(NBIN_MU_);
    energy_bin = static_cast<int>(key % static_cast<std::uint64_t>(NBIN_E_));
    wall_id = static_cast<int>(key / static_cast<std::uint64_t>(NBIN_E_));
}

double WallImpactTracker::flux3D(
    int wall_id, int energy_bin, int mu_bin) const
{
    if (wall_id < 0 || wall_id >= NWALL_ ||
        energy_bin < 0 || energy_bin >= NBIN_E_ ||
        mu_bin < 0 || mu_bin >= NBIN_MU_)
        return 0.0;
    const auto found = flux3D_.find(binKey(wall_id, energy_bin, mu_bin));
    return found == flux3D_.end() ? 0.0 : found->second;
}

double WallImpactTracker::historySumSq(
    int wall_id, int energy_bin, int mu_bin) const
{
    if (wall_id < 0 || wall_id >= NWALL_ ||
        energy_bin < 0 || energy_bin >= NBIN_E_ ||
        mu_bin < 0 || mu_bin >= NBIN_MU_)
        return 0.0;
    const auto found =
        historySumSq_.find(binKey(wall_id, energy_bin, mu_bin));
    return found == historySumSq_.end() ? 0.0 : found->second;
}

double WallImpactTracker::historyCrossProduct(
    int wall_a, int energy_a, int mu_a,
    int wall_b, int energy_b, int mu_b) const
{
    std::uint64_t first = binKey(wall_a, energy_a, mu_a);
    std::uint64_t second = binKey(wall_b, energy_b, mu_b);
    if (second < first)
        std::swap(first, second);
    const auto found =
        historyCrossProduct_.find(BinPairKey{first, second});
    return found == historyCrossProduct_.end() ? 0.0 : found->second;
}

int WallImpactTracker::findBracket(const std::vector<double> &v, double x)
{
    if (v.size() < 2)
        return 0;
    if (x <= v.front())
        return 0;
    if (x >= v.back())
        return static_cast<int>(v.size()) - 2;
    auto it = std::upper_bound(v.begin(), v.end(), x);
    int i = static_cast<int>(it - v.begin()) - 1;
    return std::max(0, std::min(i, static_cast<int>(v.size()) - 2));
}
double WallImpactTracker::interpYield(double E_eV, double theta_deg) const
{
    if (!hasYield_ || Y_E_.size() < 2 || Y_A_.size() < 2)
    {
        std::cout << "sputter calculation error!" << std::endl;
        return 0.0;
    }
    const double energy =
        std::max(Y_E_.front(), std::min(Y_E_.back(), E_eV));
    const double angle =
        std::max(Y_A_.front(), std::min(Y_A_.back(), theta_deg));
    int i = findBracket(Y_E_, energy);
    int j = findBracket(Y_A_, angle);
    const double x0 = Y_E_[i], x1 = Y_E_[i + 1];
    const double y0 = Y_A_[j], y1 = Y_A_[j + 1];
    const double t = (x1 == x0) ? 0.0 : (energy - x0) / (x1 - x0);
    const double u = (y1 == y0) ? 0.0 : (angle - y0) / (y1 - y0);
    auto at = [&](int ii, int jj) -> double
    {
        return Y_table_[ii * static_cast<int>(Y_A_.size()) + jj];
    };
    const double Y00 = at(i, j);
    const double Y10 = at(i + 1, j);
    const double Y01 = at(i, j + 1);
    const double Y11 = at(i + 1, j + 1);
    const double val = (1 - t) * (1 - u) * Y00 + t * (1 - u) * Y10 + (1 - t) * u * Y01 + t * u * Y11;
    return (val < 0.0) ? 0.0 : val;
}

bool WallImpactTracker::loadYieldTable(const std::string &path)
{
    Y_E_.clear();
    Y_A_.clear();
    Y_table_.clear();
    hasYield_ = false;

    std::ifstream fin(path.c_str());
    if (!fin)
    {
        std::cerr << "[WallImpactTracker] cannot open yield table: " << path << "\n";
        return false;
    }

    std::vector<std::string> lines;
    std::string s;
    while (std::getline(fin, s))
    {
        if (!s.empty())
            lines.push_back(s);
    }
    if (lines.size() < 2)
    {
        std::cerr << "[WallImpactTracker] yield table content too short\n";
        return false;
    }

    auto isNumber = [](const std::string &z) -> bool
    {
        char *end = nullptr;
        const double value = std::strtod(z.c_str(), &end);
        return end && *end == '\0' && std::isfinite(value);
    };
    auto split = [](const std::string &ln)
    {
        std::istringstream iss(ln);
        std::vector<std::string> tok;
        std::string w;
        while (iss >> w)
            tok.push_back(w);
        return tok;
    };

    int data_start = 1;
    bool angles_ok = false;

    // 先找 "# energy(eV) 0 15 ..." 形式
    for (auto &ln : lines)
    {
        std::string t = ln;
        t.erase(t.begin(), std::find_if(t.begin(), t.end(), [](int ch)
                                        { return !std::isspace(ch); }));
        if (!t.empty() && t[0] == '#')
        {
            auto tok = split(t.substr(1));
            std::vector<std::string> cleaned;
            for (auto &x : tok)
            {
                std::string xl = x;
                std::transform(xl.begin(), xl.end(), xl.begin(), ::tolower);
                if (xl.find("energy") != std::string::npos || xl.find("(ev)") != std::string::npos)
                    continue;
                cleaned.push_back(x);
            }
            if (!cleaned.empty() && std::all_of(cleaned.begin(), cleaned.end(), isNumber))
            {
                for (auto &x : cleaned)
                    Y_A_.push_back(std::stod(x));
                angles_ok = true;
                data_start = 0;
                break;
            }
        }
    }
    // 否则视首行为角度
    if (!angles_ok)
    {
        auto t0 = split(lines[0]);
        auto t1 = split(lines[1]);
        bool ok0 = !t0.empty() && std::all_of(t0.begin(), t0.end(), isNumber);
        bool ok1 = !t1.empty() && std::all_of(t1.begin(), t1.end(), isNumber);
        if (!(ok0 && ok1 && (t1.size() == t0.size() + 1)))
        {
            std::cerr << "[WallImpactTracker] cannot parse angles header\n";
            return false;
        }
        for (auto &x : t0)
            Y_A_.push_back(std::stod(x));
        data_start = 1;
    }
    if (Y_A_.size() < 2)
    {
        std::cerr << "[WallImpactTracker] need >=2 angles\n";
        return false;
    }
    for (std::size_t angle = 1; angle < Y_A_.size(); ++angle)
    {
        if (!(Y_A_[angle] > Y_A_[angle - 1]))
        {
            std::cerr
                << "[WallImpactTracker] yield angles must be finite and "
                   "strictly increasing\n";
            return false;
        }
    }

    // 读数据行：E + Y(angles...)
    for (size_t li = data_start; li < lines.size(); ++li)
    {
        std::string ln = lines[li];
        std::string t = ln;
        t.erase(t.begin(), std::find_if(t.begin(), t.end(), [](int ch)
                                        { return !std::isspace(ch); }));
        if (!t.empty() && t[0] == '#')
            continue;

        auto tok = split(ln);
        if (tok.empty())
            continue;
        if (!isNumber(tok[0]))
        {
            std::cerr
                << "[WallImpactTracker] malformed yield energy row "
                << (li + 1) << " in " << path << '\n';
            return false;
        }
        if (tok.size() != Y_A_.size() + 1)
        {
            std::cerr
                << "[WallImpactTracker] yield row " << (li + 1)
                << " has " << (tok.size() - 1)
                << " values; expected " << Y_A_.size()
                << " in " << path << '\n';
            return false;
        }

        Y_E_.push_back(std::stod(tok[0]));
        for (size_t j = 0; j < Y_A_.size(); ++j)
        {
            const std::string &val = tok[1 + j];
            if (!isNumber(val))
            {
                std::cerr
                    << "[WallImpactTracker] nonnumeric yield value '"
                    << val << "' at row " << (li + 1)
                    << " in " << path << '\n';
                return false;
            }
            const double y = std::stod(val);
            if (y < 0.0)
            {
                std::cerr
                    << "[WallImpactTracker] negative yield at row "
                    << (li + 1) << " in " << path << '\n';
                return false;
            }
            Y_table_.push_back(y);
        }
    }
    if (Y_E_.size() < 2)
    {
        std::cerr << "[WallImpactTracker] need >=2 energies\n";
        return false;
    }

    // 按能量升序重排
    std::vector<int> idx(Y_E_.size());
    for (int i = 0; i < (int)idx.size(); ++i)
        idx[i] = i;
    std::sort(idx.begin(), idx.end(), [&](int a, int b)
              { return Y_E_[a] < Y_E_[b]; });

    std::vector<double> E_sorted(Y_E_.size());
    std::vector<double> Y_sorted(Y_table_.size());
    const int nA = static_cast<int>(Y_A_.size());
    for (int i = 0; i < (int)Y_E_.size(); ++i)
    {
        E_sorted[i] = Y_E_[idx[i]];
        for (int j = 0; j < nA; ++j)
        {
            Y_sorted[i * nA + j] = Y_table_[idx[i] * nA + j];
        }
    }
    Y_E_.swap(E_sorted);
    Y_table_.swap(Y_sorted);
    for (std::size_t energy = 1; energy < Y_E_.size(); ++energy)
    {
        if (!(Y_E_[energy] > Y_E_[energy - 1]))
        {
            std::cerr
                << "[WallImpactTracker] yield energies must be finite and "
                   "unique in "
                << path << '\n';
            return false;
        }
    }
    hasYield_ = true;
    return true;
}

void WallImpactTracker::merge(const WallImpactTracker &other)
{
    if (!other.inited_)
        return;
    if (!inited_)
    {
        init(other.NWALL_, other.NBIN_E_, other.E_MIN_, other.E_MAX_,
             other.NBIN_MU_, other.MU_MIN_, other.MU_MAX_);
        physicalWallCount_ = other.physicalWallCount_;
        targetCount_ = other.targetCount_;
    }
    if (NWALL_ != other.NWALL_ || NBIN_E_ != other.NBIN_E_ ||
        NBIN_MU_ != other.NBIN_MU_ || E_MIN_ != other.E_MIN_ ||
        E_MAX_ != other.E_MAX_ || MU_MIN_ != other.MU_MIN_ ||
        MU_MAX_ != other.MU_MAX_)
        throw std::invalid_argument(
            "WallImpactTracker::merge received incompatible tally dimensions");
    if (history_active_ || other.history_active_)
        throw std::logic_error(
            "WallImpactTracker::merge requires completed histories");

    for (int wall = 0; wall < NWALL_; ++wall)
    {
        for (int energy = 0; energy < NBIN_E_; ++energy)
        {
            energyHist_[wall][energy] += other.energyHist_[wall][energy];
            sputterEnergyHist_[wall][energy] +=
                other.sputterEnergyHist_[wall][energy];
        }
        for (int mu = 0; mu < NBIN_MU_; ++mu)
        {
            angleHist_[wall][mu] += other.angleHist_[wall][mu];
            sputterAngleHist_[wall][mu] +=
                other.sputterAngleHist_[wall][mu];
        }
        totalFlux_[wall] += other.totalFlux_[wall];
        totalSputter_[wall] += other.totalSputter_[wall];
    }

    addMap(flux3D_, other.flux3D_);
    addMap(flux3DByPrimarySource_, other.flux3DByPrimarySource_);
    addMap(flux3DByLastCxSource_, other.flux3DByLastCxSource_);
    addMap(flux3DBySamplingStratum_, other.flux3DBySamplingStratum_);
    addMap(historySumSq_, other.historySumSq_);
    addMap(historyCrossProduct_, other.historyCrossProduct_);
    history_count_ += other.history_count_;
    for (const auto &entry : other.historyCountByPrimarySource_)
        historyCountByPrimarySource_[entry.first] += entry.second;
    addMap(historySumSqByPrimarySource_,
           other.historySumSqByPrimarySource_);
    for (const auto &source : other.historyCrossProductByPrimarySource_)
        addMap(historyCrossProductByPrimarySource_[source.first],
               source.second);
    for (const auto &entry : other.objectiveMomentsBySamplingStratum_)
    {
        RunningMoments &moments =
            objectiveMomentsBySamplingStratum_[entry.first];
        moments.count += entry.second.count;
        moments.nonzero_count += entry.second.nonzero_count;
        moments.sum += entry.second.sum;
        moments.sum_sq += entry.second.sum_sq;
    }
    if (outputLevel_ != WallH5OutputLevel::Minimal)
        historyBinScores_.insert(
            historyBinScores_.end(),
            other.historyBinScores_.begin(),
            other.historyBinScores_.end());
    if (outputLevel_ == WallH5OutputLevel::Full)
        events_.insert(events_.end(), other.events_.begin(), other.events_.end());
}

void WallImpactTracker::writeQoiSummaryCsv(
    const std::string &filename) const
{
    std::ofstream output(filename);
    if (!output)
        throw std::runtime_error(
            "Cannot create wall QoI summary: " + filename);
    output
        << "row_type,qoi,units,sampling_stratum,primary_species,primary_source,"
           "history_count,nonzero_history_count,minimum_nonzero_histories,"
           "estimate,variance_of_sum,standard_error,ci95_low,ci95_high,"
           "under_resolved,uncertainty_status\n";
    output << std::scientific << std::setprecision(12);
    std::vector<std::pair<int, RunningMoments>> rows(
        objectiveMomentsBySamplingStratum_.begin(),
        objectiveMomentsBySamplingStratum_.end());
    std::sort(rows.begin(), rows.end(),
              [](const auto &left, const auto &right)
              { return left.first < right.first; });
    const char *qoi_name = wallObjectiveName(mcObjective_);
    const char *qoi_units = wallObjectiveUnits(mcObjective_);
    for (const auto &entry : rows)
    {
        const RunningMoments &moments = entry.second;
        const double sample_variance =
            moments.count > 1
                ? std::max(
                      0.0,
                      (moments.sum_sq -
                       moments.sum * moments.sum /
                           static_cast<double>(moments.count)) /
                          static_cast<double>(moments.count - 1))
                : 0.0;
        const double variance_of_sum =
            static_cast<double>(moments.count) * sample_variance;
        const bool under_resolved =
            moments.count < 2 ||
            moments.nonzero_count <
            static_cast<std::uint64_t>(minimumNonzeroHistories_);
        // The sample variance is defined as soon as there are two histories. A stratum with
        // too few nonzero objective histories stays flagged under_resolved: its interval is
        // reported, but it must not be read as a resolved rare-event uncertainty.
        const bool has_variance = moments.count >= 2;
        const double standard_error =
            has_variance
                ? std::sqrt(std::max(0.0, variance_of_sum))
                : std::numeric_limits<double>::quiet_NaN();
        const double ci95_low =
            has_variance
                ? moments.sum - 1.959963984540054 * standard_error
                : std::numeric_limits<double>::quiet_NaN();
        const double ci95_high =
            has_variance
                ? moments.sum + 1.959963984540054 * standard_error
                : std::numeric_limits<double>::quiet_NaN();
        output << "stratum," << qoi_name << ',' << qoi_units << ','
               << entry.first << ','
               << entry.first / SamplingSourceStride << ','
               << entry.first % SamplingSourceStride << ','
               << moments.count << ',' << moments.nonzero_count << ','
               << minimumNonzeroHistories_ << ',' << moments.sum << ','
               << variance_of_sum << ',' << standard_error << ','
               << ci95_low << ',' << ci95_high << ','
               << (under_resolved ? 1 : 0) << ','
               << (under_resolved ? "under_resolved" : "resolved")
               << '\n';
    }
    const WallQoiSummary total = qoiSummary();
    std::uint64_t total_nonzero_histories = 0;
    for (const auto &entry : rows)
        total_nonzero_histories += entry.second.nonzero_count;
    output << "total," << qoi_name << ',' << qoi_units
           << ",-1,-1,-1," << history_count_ << ','
           << total_nonzero_histories << ','
           << minimumNonzeroHistories_ << ','
           << total.estimate << ',' << total.variance_of_sum << ','
           << total.standard_error << ',' << total.ci95_low << ','
           << total.ci95_high << ','
           << (total.uncertainty_is_valid ? 0 : 1) << ','
           << (total.uncertainty_is_valid
                   ? "resolved"
                   : "under_resolved")
           << '\n';
}

void WallImpactTracker::writeH5(const std::string &filename, const std::string &groupname) const
{
    using namespace H5;

    H5File file(filename, H5F_ACC_TRUNC);

    Group g = file.createGroup(groupname);

    DataSpace scalar_space(H5S_SCALAR);
    g.createAttribute("inited", PredType::NATIVE_HBOOL, scalar_space).write(PredType::NATIVE_HBOOL, &inited_);
    g.createAttribute("NWALL", PredType::NATIVE_INT, scalar_space).write(PredType::NATIVE_INT, &NWALL_);
    g.createAttribute("physical_wall_count", PredType::NATIVE_INT, scalar_space).write(PredType::NATIVE_INT, &physicalWallCount_);
    g.createAttribute("target_count", PredType::NATIVE_INT, scalar_space).write(PredType::NATIVE_INT, &targetCount_);
    g.createAttribute("NBIN_E", PredType::NATIVE_INT, scalar_space).write(PredType::NATIVE_INT, &NBIN_E_);
    g.createAttribute("NBIN_MU", PredType::NATIVE_INT, scalar_space).write(PredType::NATIVE_INT, &NBIN_MU_);
    g.createAttribute("E_min", PredType::NATIVE_DOUBLE, scalar_space).write(PredType::NATIVE_DOUBLE, &E_MIN_);
    g.createAttribute("E_max", PredType::NATIVE_DOUBLE, scalar_space).write(PredType::NATIVE_DOUBLE, &E_MAX_);
    g.createAttribute("mu_min", PredType::NATIVE_DOUBLE, scalar_space).write(PredType::NATIVE_DOUBLE, &MU_MIN_);
    g.createAttribute("mu_max", PredType::NATIVE_DOUBLE, scalar_space).write(PredType::NATIVE_DOUBLE, &MU_MAX_);
    const int schema_version = 8;
    const int output_level = static_cast<int>(outputLevel_);
    const int mc_objective = static_cast<int>(mcObjective_);
    const int energy_overflow_in_last_bin = 1;
    g.createAttribute("schema_version", PredType::NATIVE_INT, scalar_space)
        .write(PredType::NATIVE_INT, &schema_version);
    g.createAttribute("output_level", PredType::NATIVE_INT, scalar_space)
        .write(PredType::NATIVE_INT, &output_level);
    g.createAttribute("energy_overflow_in_last_bin",
                      PredType::NATIVE_INT, scalar_space)
        .write(PredType::NATIVE_INT, &energy_overflow_in_last_bin);
    g.createAttribute("chunk_rows", PredType::NATIVE_INT, scalar_space)
        .write(PredType::NATIVE_INT, &chunkRows_);
    g.createAttribute("compression_level", PredType::NATIVE_INT, scalar_space)
        .write(PredType::NATIVE_INT, &compressionLevel_);
    g.createAttribute("mc_objective", PredType::NATIVE_INT, scalar_space)
        .write(PredType::NATIVE_INT, &mc_objective);
    g.createAttribute("high_energy_threshold_eV",
                      PredType::NATIVE_DOUBLE, scalar_space)
        .write(PredType::NATIVE_DOUBLE, &highEnergyThresholdEV_);
    g.createAttribute("minimum_nonzero_histories",
                      PredType::NATIVE_INT, scalar_space)
        .write(PredType::NATIVE_INT, &minimumNonzeroHistories_);
    g.createAttribute("random_seed", PredType::NATIVE_UINT64, scalar_space)
        .write(PredType::NATIVE_UINT64, &runMetadata_.random_seed);
    writeStringAttribute(
        g, "mc_objective_name", wallObjectiveName(mcObjective_));
    writeStringAttribute(g, "setting_file", runMetadata_.setting_file);
    writeStringAttribute(g, "code_version", runMetadata_.code_version);
    writeStringAttribute(g, "output_mode", runMetadata_.output_mode);
    writeStringAttribute(
        g, "yield_out_of_range_policy", "clamp_to_table");
    writeCountAttribute(g, "history_count", history_count_);

    if (!inited_)
        return;

    Group surface_group = g.createGroup("surface_metadata");
    std::vector<int> surface_wall_id, metadata_surface_type;
    std::vector<int> metadata_surface_index;
    std::vector<double> surface_area, surface_midpoint_r;
    std::vector<double> surface_midpoint_z, surface_normal_r;
    std::vector<double> surface_normal_z, surface_poloidal_s;
    surface_wall_id.reserve(surfaceMetadata_.size());
    metadata_surface_type.reserve(surfaceMetadata_.size());
    metadata_surface_index.reserve(surfaceMetadata_.size());
    surface_area.reserve(surfaceMetadata_.size());
    surface_midpoint_r.reserve(surfaceMetadata_.size());
    surface_midpoint_z.reserve(surfaceMetadata_.size());
    surface_normal_r.reserve(surfaceMetadata_.size());
    surface_normal_z.reserve(surfaceMetadata_.size());
    surface_poloidal_s.reserve(surfaceMetadata_.size());
    for (std::size_t wall = 0; wall < surfaceMetadata_.size(); ++wall)
    {
        const WallSurfaceMetadata &surface = surfaceMetadata_[wall];
        surface_wall_id.push_back(static_cast<int>(wall));
        metadata_surface_type.push_back(surface.surface_type);
        metadata_surface_index.push_back(surface.surface_index);
        surface_area.push_back(surface.area_m2);
        surface_midpoint_r.push_back(surface.midpoint_r_m);
        surface_midpoint_z.push_back(surface.midpoint_z_m);
        surface_normal_r.push_back(surface.normal_r);
        surface_normal_z.push_back(surface.normal_z);
        surface_poloidal_s.push_back(surface.poloidal_s_m);
    }
    writeCompressed1D(surface_group, "wall_id", surface_wall_id,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(surface_group, "surface_type", metadata_surface_type,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(surface_group, "surface_index", metadata_surface_index,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(surface_group, "area_m2", surface_area,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);
    writeCompressed1D(surface_group, "midpoint_r_m", surface_midpoint_r,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);
    writeCompressed1D(surface_group, "midpoint_z_m", surface_midpoint_z,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);
    writeCompressed1D(surface_group, "normal_r", surface_normal_r,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);
    writeCompressed1D(surface_group, "normal_z", surface_normal_z,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);
    writeCompressed1D(surface_group, "poloidal_s_m", surface_poloidal_s,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);
    writeStringAttribute(surface_group, "area_units", "m2");
    writeStringAttribute(surface_group, "coordinate_units", "m");
    writeStringAttribute(surface_group, "surface_type_11", "physical_wall");
    writeStringAttribute(surface_group, "surface_type_1", "target");
    writeStringAttribute(
        surface_group, "normal_convention", "plasma-facing_inward");

    auto writeSparseFlux = [&](Group &parent,
                               const std::unordered_map<std::uint64_t, double> &values)
    {
        std::vector<std::pair<std::uint64_t, double>> sorted(
            values.begin(), values.end());
        std::sort(sorted.begin(), sorted.end(),
                  [](const auto &left, const auto &right)
                  { return left.first < right.first; });

        std::vector<int> walls, energies, mus;
        std::vector<double> sums;
        walls.reserve(sorted.size());
        energies.reserve(sorted.size());
        mus.reserve(sorted.size());
        sums.reserve(sorted.size());
        for (const auto &entry : sorted)
        {
            int wall = -1, energy = -1, mu = -1;
            decodeBinKey(entry.first, wall, energy, mu);
            walls.push_back(wall);
            energies.push_back(energy);
            mus.push_back(mu);
            sums.push_back(entry.second);
        }
        writeCountAttribute(parent, "nonzero_count", sorted.size());
        writeCompressed1D(parent, "wall", walls, PredType::NATIVE_INT,
                          chunkRows_, compressionLevel_);
        writeCompressed1D(parent, "energy_bin", energies, PredType::NATIVE_INT,
                          chunkRows_, compressionLevel_);
        writeCompressed1D(parent, "mu_bin", mus, PredType::NATIVE_INT,
                          chunkRows_, compressionLevel_);
        writeCompressed1D(parent, "sum", sums, PredType::NATIVE_DOUBLE,
                          chunkRows_, compressionLevel_);
    };

    auto writeLabeledFlux =
        [&](Group &parent,
            const std::unordered_map<LabeledBinKey, double,
                                     LabeledBinKeyHash> &values)
    {
        std::vector<std::pair<LabeledBinKey, double>> sorted(
            values.begin(), values.end());
        std::sort(sorted.begin(), sorted.end(),
                  [](const auto &left, const auto &right)
                  {
                      return std::tie(left.first.label, left.first.bin) <
                             std::tie(right.first.label, right.first.bin);
                  });

        std::vector<int> labels, walls, energies, mus;
        std::vector<double> sums;
        labels.reserve(sorted.size());
        walls.reserve(sorted.size());
        energies.reserve(sorted.size());
        mus.reserve(sorted.size());
        sums.reserve(sorted.size());
        for (const auto &entry : sorted)
        {
            int wall = -1, energy = -1, mu = -1;
            decodeBinKey(entry.first.bin, wall, energy, mu);
            labels.push_back(entry.first.label);
            walls.push_back(wall);
            energies.push_back(energy);
            mus.push_back(mu);
            sums.push_back(entry.second);
        }
        writeCountAttribute(parent, "nonzero_count", sorted.size());
        writeCompressed1D(parent, "source", labels, PredType::NATIVE_INT,
                          chunkRows_, compressionLevel_);
        writeCompressed1D(parent, "wall", walls, PredType::NATIVE_INT,
                          chunkRows_, compressionLevel_);
        writeCompressed1D(parent, "energy_bin", energies, PredType::NATIVE_INT,
                          chunkRows_, compressionLevel_);
        writeCompressed1D(parent, "mu_bin", mus, PredType::NATIVE_INT,
                          chunkRows_, compressionLevel_);
        writeCompressed1D(parent, "sum", sums, PredType::NATIVE_DOUBLE,
                          chunkRows_, compressionLevel_);
    };

    Group flux_group = g.createGroup("flux3d");
    writeSparseFlux(flux_group, flux3D_);
    writeCompressed1D(g, "totalFlux", totalFlux_, PredType::NATIVE_DOUBLE,
                      chunkRows_, compressionLevel_);

    Group qoi_group = g.createGroup("qoi");
    writeStringAttribute(
        qoi_group, "name", wallObjectiveName(mcObjective_));
    writeStringAttribute(
        qoi_group, "units", wallObjectiveUnits(mcObjective_));
    const WallQoiSummary qoi_summary = qoiSummary();
    const double qoi_total = qoi_summary.estimate;
    const double qoi_variance = qoi_summary.variance_of_sum;
    const double qoi_standard_error = qoi_summary.standard_error;
    const double qoi_ci95_low = qoi_summary.ci95_low;
    const double qoi_ci95_high = qoi_summary.ci95_high;
    const int qoi_uncertainty_is_valid =
        qoi_summary.uncertainty_is_valid ? 1 : 0;
    qoi_group.createAttribute(
        "estimate", PredType::NATIVE_DOUBLE, scalar_space)
        .write(PredType::NATIVE_DOUBLE, &qoi_total);
    qoi_group.createAttribute(
        "stratified_variance_of_sum",
        PredType::NATIVE_DOUBLE, scalar_space)
        .write(PredType::NATIVE_DOUBLE, &qoi_variance);
    qoi_group.createAttribute(
        "standard_error", PredType::NATIVE_DOUBLE, scalar_space)
        .write(PredType::NATIVE_DOUBLE, &qoi_standard_error);
    qoi_group.createAttribute(
        "ci95_low", PredType::NATIVE_DOUBLE, scalar_space)
        .write(PredType::NATIVE_DOUBLE, &qoi_ci95_low);
    qoi_group.createAttribute(
        "ci95_high", PredType::NATIVE_DOUBLE, scalar_space)
        .write(PredType::NATIVE_DOUBLE, &qoi_ci95_high);
    qoi_group.createAttribute(
        "uncertainty_is_valid", PredType::NATIVE_INT, scalar_space)
        .write(PredType::NATIVE_INT, &qoi_uncertainty_is_valid);
    qoi_group.createAttribute(
        "under_resolved_strata", PredType::NATIVE_UINT64, scalar_space)
        .write(
            PredType::NATIVE_UINT64,
            &qoi_summary.under_resolved_strata);
    writeStringAttribute(
        qoi_group, "uncertainty_status",
        qoi_summary.uncertainty_is_valid
            ? "resolved"
            : "under_resolved");

    std::vector<std::pair<int, RunningMoments>> qoi_rows(
        objectiveMomentsBySamplingStratum_.begin(),
        objectiveMomentsBySamplingStratum_.end());
    std::sort(qoi_rows.begin(), qoi_rows.end(),
              [](const auto &left, const auto &right)
              { return left.first < right.first; });
    std::vector<int> qoi_stratum, qoi_source, qoi_species;
    std::vector<std::uint64_t> qoi_count, qoi_nonzero_count;
    std::vector<int> qoi_under_resolved;
    std::vector<double> qoi_sum, qoi_sum_sq;
    std::vector<double> qoi_sample_variance, qoi_variance_of_sum;
    std::vector<double> qoi_standard_error_by_stratum;
    std::vector<double> qoi_ci95_low_by_stratum;
    std::vector<double> qoi_ci95_high_by_stratum;
    std::uint64_t pooled_count = 0;
    double pooled_sum = 0.0;
    double pooled_sum_sq = 0.0;
    for (const auto &entry : qoi_rows)
    {
        const RunningMoments &moments = entry.second;
        const double sample_variance =
            moments.count > 1
                ? std::max(
                      0.0,
                      (moments.sum_sq -
                       moments.sum * moments.sum /
                           static_cast<double>(moments.count)) /
                          static_cast<double>(moments.count - 1))
                : 0.0;
        const double variance_of_sum =
            static_cast<double>(moments.count) * sample_variance;
        const bool under_resolved =
            moments.count < 2 ||
            moments.nonzero_count <
            static_cast<std::uint64_t>(minimumNonzeroHistories_);
        // as in the CSV: the interval exists once the sample variance does (two histories);
        // under_resolved only flags it
        const bool has_variance = moments.count >= 2;
        const double standard_error =
            has_variance
                ? std::sqrt(std::max(0.0, variance_of_sum))
                : std::numeric_limits<double>::quiet_NaN();
        qoi_stratum.push_back(entry.first);
        qoi_species.push_back(entry.first / SamplingSourceStride);
        qoi_source.push_back(entry.first % SamplingSourceStride);
        qoi_count.push_back(moments.count);
        qoi_nonzero_count.push_back(moments.nonzero_count);
        qoi_under_resolved.push_back(under_resolved ? 1 : 0);
        qoi_sum.push_back(moments.sum);
        qoi_sum_sq.push_back(moments.sum_sq);
        qoi_sample_variance.push_back(sample_variance);
        qoi_variance_of_sum.push_back(variance_of_sum);
        qoi_standard_error_by_stratum.push_back(standard_error);
        qoi_ci95_low_by_stratum.push_back(
            moments.sum - 1.959963984540054 * standard_error);
        qoi_ci95_high_by_stratum.push_back(
            moments.sum + 1.959963984540054 * standard_error);
        pooled_count += moments.count;
        pooled_sum += moments.sum;
        pooled_sum_sq += moments.sum_sq;
    }
    writeCompressed1D(qoi_group, "sampling_stratum", qoi_stratum,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(qoi_group, "primary_source", qoi_source,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(qoi_group, "primary_species", qoi_species,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(qoi_group, "history_count", qoi_count,
                      PredType::NATIVE_UINT64, chunkRows_, compressionLevel_);
    writeCompressed1D(qoi_group, "nonzero_history_count",
                      qoi_nonzero_count,
                      PredType::NATIVE_UINT64, chunkRows_,
                      compressionLevel_);
    writeCompressed1D(qoi_group, "under_resolved",
                      qoi_under_resolved,
                      PredType::NATIVE_INT, chunkRows_,
                      compressionLevel_);
    writeCompressed1D(qoi_group, "sum", qoi_sum,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);
    writeCompressed1D(qoi_group, "sum_sq", qoi_sum_sq,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);
    writeCompressed1D(qoi_group, "sample_variance", qoi_sample_variance,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);
    writeCompressed1D(qoi_group, "variance_of_sum", qoi_variance_of_sum,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);
    writeCompressed1D(qoi_group, "standard_error",
                      qoi_standard_error_by_stratum,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);
    writeCompressed1D(qoi_group, "ci95_low", qoi_ci95_low_by_stratum,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);
    writeCompressed1D(qoi_group, "ci95_high", qoi_ci95_high_by_stratum,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);

    const double pooled_sample_variance =
        pooled_count > 1
            ? std::max(
                  0.0,
                  (pooled_sum_sq -
                   pooled_sum * pooled_sum /
                       static_cast<double>(pooled_count)) /
                      static_cast<double>(pooled_count - 1))
            : 0.0;
    const double pooled_variance_of_sum =
        static_cast<double>(pooled_count) * pooled_sample_variance;
    const int pooled_diagnostic_only = 1;
    qoi_group.createAttribute(
        "pooled_variance_diagnostic_only",
        PredType::NATIVE_DOUBLE, scalar_space)
        .write(PredType::NATIVE_DOUBLE, &pooled_variance_of_sum);
    qoi_group.createAttribute(
        "pooled_variance_is_diagnostic_only",
        PredType::NATIVE_INT, scalar_space)
        .write(PredType::NATIVE_INT, &pooled_diagnostic_only);

    if (outputLevel_ == WallH5OutputLevel::Minimal)
        return;

    Group primary_group = g.createGroup("by_primary_source");
    writeLabeledFlux(primary_group, flux3DByPrimarySource_);
    Group last_cx_group = g.createGroup("by_last_cx_source");
    writeLabeledFlux(last_cx_group, flux3DByLastCxSource_);

    Group history_group = g.createGroup("history");
    writeCountAttribute(history_group, "count", history_count_);
    Group sparse_score_group =
        history_group.createGroup("sparse_scores");
    std::vector<HistoryBinScore> sparse_score_rows =
        historyBinScores_;
    std::sort(
        sparse_score_rows.begin(), sparse_score_rows.end(),
        [](const HistoryBinScore &left,
           const HistoryBinScore &right)
        {
            return std::tie(
                       left.sampling_stratum,
                       left.history_id, left.bin) <
                   std::tie(
                       right.sampling_stratum,
                       right.history_id, right.bin);
        });
    std::vector<std::uint64_t> sparse_history_id;
    std::vector<int> sparse_sampling_stratum;
    std::vector<int> sparse_wall, sparse_energy, sparse_mu;
    std::vector<double> sparse_score;
    sparse_history_id.reserve(sparse_score_rows.size());
    sparse_sampling_stratum.reserve(sparse_score_rows.size());
    sparse_wall.reserve(sparse_score_rows.size());
    sparse_energy.reserve(sparse_score_rows.size());
    sparse_mu.reserve(sparse_score_rows.size());
    sparse_score.reserve(sparse_score_rows.size());
    for (const HistoryBinScore &row : sparse_score_rows)
    {
        int wall = -1;
        int energy = -1;
        int mu = -1;
        decodeBinKey(row.bin, wall, energy, mu);
        sparse_history_id.push_back(row.history_id);
        sparse_sampling_stratum.push_back(
            row.sampling_stratum);
        sparse_wall.push_back(wall);
        sparse_energy.push_back(energy);
        sparse_mu.push_back(mu);
        sparse_score.push_back(row.score);
    }
    writeCountAttribute(
        sparse_score_group, "nonzero_count",
        sparse_score_rows.size());
    writeCompressed1D(
        sparse_score_group, "history_id",
        sparse_history_id, PredType::NATIVE_UINT64,
        chunkRows_, compressionLevel_);
    writeCompressed1D(
        sparse_score_group, "sampling_stratum",
        sparse_sampling_stratum, PredType::NATIVE_INT,
        chunkRows_, compressionLevel_);
    writeCompressed1D(
        sparse_score_group, "wall", sparse_wall,
        PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(
        sparse_score_group, "energy_bin", sparse_energy,
        PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(
        sparse_score_group, "mu_bin", sparse_mu,
        PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(
        sparse_score_group, "sum", sparse_score,
        PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);
    std::vector<std::pair<std::uint64_t, double>> history_bins(
        flux3D_.begin(), flux3D_.end());
    std::sort(history_bins.begin(), history_bins.end(),
              [](const auto &left, const auto &right)
              { return left.first < right.first; });
    std::vector<int> history_wall, history_energy, history_mu;
    std::vector<double> history_sum, history_sum_sq, history_variance;
    std::vector<double> history_variance_of_sum;
    for (const auto &entry : history_bins)
    {
        int wall = -1, energy = -1, mu = -1;
        decodeBinKey(entry.first, wall, energy, mu);
        history_wall.push_back(wall);
        history_energy.push_back(energy);
        history_mu.push_back(mu);
        history_sum.push_back(entry.second);
        const auto found = historySumSq_.find(entry.first);
        history_sum_sq.push_back(
            found == historySumSq_.end() ? 0.0 : found->second);
        const double sum_sq =
            found == historySumSq_.end() ? 0.0 : found->second;
        const double variance =
            history_count_ > 1
                ? (sum_sq - entry.second * entry.second /
                                static_cast<double>(history_count_)) /
                      static_cast<double>(history_count_ - 1)
                : 0.0;
        history_variance.push_back(variance);
        history_variance_of_sum.push_back(
            static_cast<double>(history_count_) * variance);
    }
    writeCompressed1D(history_group, "wall", history_wall,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(history_group, "energy_bin", history_energy,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(history_group, "mu_bin", history_mu,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(history_group, "sum", history_sum,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);
    writeCompressed1D(history_group, "sum_sq", history_sum_sq,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);
    writeCompressed1D(history_group, "variance", history_variance,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);
    writeCompressed1D(history_group, "variance_of_sum",
                      history_variance_of_sum,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);

    Group stratified_group =
        history_group.createGroup("by_sampling_stratum");
    std::vector<std::pair<LabeledBinKey, double>> stratified_rows(
        flux3DBySamplingStratum_.begin(),
        flux3DBySamplingStratum_.end());
    std::sort(stratified_rows.begin(), stratified_rows.end(),
              [](const auto &left, const auto &right)
              {
                  return std::tie(left.first.label, left.first.bin) <
                         std::tie(right.first.label, right.first.bin);
              });
    std::vector<int> sampling_stratum, stratum_primary_source;
    std::vector<int> stratum_primary_species, stratum_wall;
    std::vector<int> stratum_energy, stratum_mu;
    std::vector<std::uint64_t> stratum_count;
    std::vector<double> stratum_sum, stratum_sum_sq, stratum_variance;
    std::vector<double> stratum_variance_of_sum;
    for (const auto &entry : stratified_rows)
    {
        int wall = -1, energy = -1, mu = -1;
        decodeBinKey(entry.first.bin, wall, energy, mu);
        const auto count_found =
            historyCountByPrimarySource_.find(entry.first.label);
        const std::uint64_t count =
            count_found == historyCountByPrimarySource_.end()
                ? 0 : count_found->second;
        const auto sum_sq_found =
            historySumSqByPrimarySource_.find(entry.first);
        const double sum_sq =
            sum_sq_found == historySumSqByPrimarySource_.end()
                ? 0.0 : sum_sq_found->second;
        sampling_stratum.push_back(entry.first.label);
        stratum_primary_species.push_back(
            entry.first.label / SamplingSourceStride);
        stratum_primary_source.push_back(
            entry.first.label % SamplingSourceStride);
        stratum_count.push_back(count);
        stratum_wall.push_back(wall);
        stratum_energy.push_back(energy);
        stratum_mu.push_back(mu);
        stratum_sum.push_back(entry.second);
        stratum_sum_sq.push_back(sum_sq);
        const double variance =
            count > 1
                ? (sum_sq - entry.second * entry.second /
                                static_cast<double>(count)) /
                      static_cast<double>(count - 1)
                : 0.0;
        stratum_variance.push_back(variance);
        stratum_variance_of_sum.push_back(
            static_cast<double>(count) * variance);
    }
    writeCompressed1D(stratified_group, "sampling_stratum", sampling_stratum,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(stratified_group, "primary_source",
                      stratum_primary_source,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(stratified_group, "primary_species",
                      stratum_primary_species,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(stratified_group, "history_count", stratum_count,
                      PredType::NATIVE_UINT64, chunkRows_, compressionLevel_);
    writeCompressed1D(stratified_group, "wall", stratum_wall,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(stratified_group, "energy_bin", stratum_energy,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(stratified_group, "mu_bin", stratum_mu,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(stratified_group, "sum", stratum_sum,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);
    writeCompressed1D(stratified_group, "sum_sq", stratum_sum_sq,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);
    writeCompressed1D(stratified_group, "variance", stratum_variance,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);
    writeCompressed1D(stratified_group, "variance_of_sum",
                      stratum_variance_of_sum,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);

    struct SourceCrossRow
    {
        int source{0};
        BinPairKey pair;
        double sum_product{0.0};
    };
    std::vector<SourceCrossRow> source_cross_rows;
    for (const auto &source : historyCrossProductByPrimarySource_)
        for (const auto &entry : source.second)
            source_cross_rows.push_back(
                {source.first, entry.first, entry.second});
    std::sort(source_cross_rows.begin(), source_cross_rows.end(),
              [](const SourceCrossRow &left, const SourceCrossRow &right)
              {
                  return std::tie(left.source, left.pair.first,
                                  left.pair.second) <
                         std::tie(right.source, right.pair.first,
                                  right.pair.second);
              });
    Group source_cross_group = stratified_group.createGroup("cross");
    std::vector<int> source_cross_source;
    std::vector<int> source_cross_primary_source;
    std::vector<int> source_cross_primary_species;
    std::vector<std::uint64_t> source_cross_count;
    std::vector<int> source_wall_first, source_energy_first, source_mu_first;
    std::vector<int> source_wall_second, source_energy_second, source_mu_second;
    std::vector<double> source_sum_product, source_covariance;
    std::vector<double> source_covariance_of_sum;
    for (const SourceCrossRow &row : source_cross_rows)
    {
        int wall_first = -1, energy_first = -1, mu_first = -1;
        int wall_second = -1, energy_second = -1, mu_second = -1;
        decodeBinKey(row.pair.first, wall_first, energy_first, mu_first);
        decodeBinKey(row.pair.second, wall_second, energy_second, mu_second);
        const std::uint64_t count =
            historyCountByPrimarySource_.at(row.source);
        const auto first_sum = flux3DBySamplingStratum_.find(
            LabeledBinKey{row.source, row.pair.first});
        const auto second_sum = flux3DBySamplingStratum_.find(
            LabeledBinKey{row.source, row.pair.second});
        const double first_value =
            first_sum == flux3DBySamplingStratum_.end() ? 0.0
                                                        : first_sum->second;
        const double second_value =
            second_sum == flux3DBySamplingStratum_.end() ? 0.0
                                                         : second_sum->second;
        source_cross_source.push_back(row.source);
        source_cross_primary_species.push_back(
            row.source / SamplingSourceStride);
        source_cross_primary_source.push_back(
            row.source % SamplingSourceStride);
        source_cross_count.push_back(count);
        source_wall_first.push_back(wall_first);
        source_energy_first.push_back(energy_first);
        source_mu_first.push_back(mu_first);
        source_wall_second.push_back(wall_second);
        source_energy_second.push_back(energy_second);
        source_mu_second.push_back(mu_second);
        source_sum_product.push_back(row.sum_product);
        const double covariance =
            count > 1
                ? (row.sum_product -
                   first_value * second_value /
                       static_cast<double>(count)) /
                      static_cast<double>(count - 1)
                : 0.0;
        source_covariance.push_back(covariance);
        source_covariance_of_sum.push_back(
            static_cast<double>(count) * covariance);
    }
    writeCompressed1D(source_cross_group, "sampling_stratum",
                      source_cross_source, PredType::NATIVE_INT,
                      chunkRows_, compressionLevel_);
    writeCompressed1D(source_cross_group, "primary_source",
                      source_cross_primary_source, PredType::NATIVE_INT,
                      chunkRows_, compressionLevel_);
    writeCompressed1D(source_cross_group, "primary_species",
                      source_cross_primary_species, PredType::NATIVE_INT,
                      chunkRows_, compressionLevel_);
    writeCompressed1D(source_cross_group, "history_count",
                      source_cross_count, PredType::NATIVE_UINT64,
                      chunkRows_, compressionLevel_);
    writeCompressed1D(source_cross_group, "wall_first", source_wall_first,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(source_cross_group, "energy_bin_first",
                      source_energy_first, PredType::NATIVE_INT,
                      chunkRows_, compressionLevel_);
    writeCompressed1D(source_cross_group, "mu_bin_first", source_mu_first,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(source_cross_group, "wall_second", source_wall_second,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(source_cross_group, "energy_bin_second",
                      source_energy_second, PredType::NATIVE_INT,
                      chunkRows_, compressionLevel_);
    writeCompressed1D(source_cross_group, "mu_bin_second", source_mu_second,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(source_cross_group, "sum_product",
                      source_sum_product, PredType::NATIVE_DOUBLE,
                      chunkRows_, compressionLevel_);
    writeCompressed1D(source_cross_group, "covariance",
                      source_covariance, PredType::NATIVE_DOUBLE,
                      chunkRows_, compressionLevel_);
    writeCompressed1D(source_cross_group, "covariance_of_sum",
                      source_covariance_of_sum, PredType::NATIVE_DOUBLE,
                      chunkRows_, compressionLevel_);

    Group cross_group = history_group.createGroup("cross");
    std::vector<std::pair<BinPairKey, double>> cross_rows(
        historyCrossProduct_.begin(), historyCrossProduct_.end());
    std::sort(cross_rows.begin(), cross_rows.end(),
              [](const auto &left, const auto &right)
              {
                  return std::tie(left.first.first, left.first.second) <
                         std::tie(right.first.first, right.first.second);
              });
    std::vector<std::uint64_t> cross_first, cross_second;
    std::vector<int> cross_wall_first, cross_energy_first, cross_mu_first;
    std::vector<int> cross_wall_second, cross_energy_second, cross_mu_second;
    std::vector<double> cross_sum, covariance, covariance_of_sum;
    for (const auto &entry : cross_rows)
    {
        cross_first.push_back(entry.first.first);
        cross_second.push_back(entry.first.second);
        cross_sum.push_back(entry.second);
        int wall_first = -1, energy_first = -1, mu_first = -1;
        int wall_second = -1, energy_second = -1, mu_second = -1;
        decodeBinKey(entry.first.first, wall_first, energy_first, mu_first);
        decodeBinKey(entry.first.second, wall_second, energy_second, mu_second);
        cross_wall_first.push_back(wall_first);
        cross_energy_first.push_back(energy_first);
        cross_mu_first.push_back(mu_first);
        cross_wall_second.push_back(wall_second);
        cross_energy_second.push_back(energy_second);
        cross_mu_second.push_back(mu_second);
        const auto sum_first = flux3D_.find(entry.first.first);
        const auto sum_second = flux3D_.find(entry.first.second);
        const double first_value =
            sum_first == flux3D_.end() ? 0.0 : sum_first->second;
        const double second_value =
            sum_second == flux3D_.end() ? 0.0 : sum_second->second;
        const double covariance_value =
            history_count_ > 1
                ? (entry.second -
                   first_value * second_value /
                       static_cast<double>(history_count_)) /
                      static_cast<double>(history_count_ - 1)
                : 0.0;
        covariance.push_back(covariance_value);
        covariance_of_sum.push_back(
            static_cast<double>(history_count_) * covariance_value);
    }
    writeCountAttribute(cross_group, "nonzero_count", cross_rows.size());
    writeCompressed1D(cross_group, "bin_first", cross_first,
                      PredType::NATIVE_UINT64, chunkRows_, compressionLevel_);
    writeCompressed1D(cross_group, "bin_second", cross_second,
                      PredType::NATIVE_UINT64, chunkRows_, compressionLevel_);
    writeCompressed1D(cross_group, "wall_first", cross_wall_first,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(cross_group, "energy_bin_first", cross_energy_first,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(cross_group, "mu_bin_first", cross_mu_first,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(cross_group, "wall_second", cross_wall_second,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(cross_group, "energy_bin_second", cross_energy_second,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(cross_group, "mu_bin_second", cross_mu_second,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(cross_group, "sum_product", cross_sum,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);
    writeCompressed1D(cross_group, "covariance", covariance,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);
    writeCompressed1D(cross_group, "covariance_of_sum", covariance_of_sum,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);

    Group pilot_group =
        g.createGroup("history_score_by_sampling_stratum");
    std::vector<std::pair<int, RunningMoments>> pilot_rows(
        objectiveMomentsBySamplingStratum_.begin(),
        objectiveMomentsBySamplingStratum_.end());
    std::sort(pilot_rows.begin(), pilot_rows.end(),
              [](const auto &left, const auto &right)
              { return left.first < right.first; });
    std::vector<int> pilot_stratum, pilot_source, pilot_species;
    std::vector<std::uint64_t> pilot_count, pilot_nonzero_count;
    std::vector<double> pilot_sum, pilot_sum_sq;
    for (const auto &entry : pilot_rows)
    {
        pilot_stratum.push_back(entry.first);
        pilot_species.push_back(entry.first / SamplingSourceStride);
        pilot_source.push_back(entry.first % SamplingSourceStride);
        pilot_count.push_back(entry.second.count);
        pilot_nonzero_count.push_back(entry.second.nonzero_count);
        pilot_sum.push_back(entry.second.sum);
        pilot_sum_sq.push_back(entry.second.sum_sq);
    }
    writeCompressed1D(pilot_group, "sampling_stratum", pilot_stratum,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(pilot_group, "primary_source", pilot_source,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(pilot_group, "primary_species", pilot_species,
                      PredType::NATIVE_INT, chunkRows_, compressionLevel_);
    writeCompressed1D(pilot_group, "count", pilot_count,
                      PredType::NATIVE_UINT64, chunkRows_, compressionLevel_);
    writeCompressed1D(pilot_group, "nonzero_history_count",
                      pilot_nonzero_count,
                      PredType::NATIVE_UINT64, chunkRows_,
                      compressionLevel_);
    writeCompressed1D(pilot_group, "sum", pilot_sum,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);
    writeCompressed1D(pilot_group, "sum_sq", pilot_sum_sq,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);

    std::vector<double> bufE(NWALL_ * NBIN_E_, 0.0);
    std::vector<double> bufA(NWALL_ * NBIN_MU_, 0.0);
    std::vector<double> bufSE(NWALL_ * NBIN_E_, 0.0);
    std::vector<double> bufSA(NWALL_ * NBIN_MU_, 0.0);
    for (int wall = 0; wall < NWALL_; ++wall)
    {
        for (int energy = 0; energy < NBIN_E_; ++energy)
        {
            bufE[wall * NBIN_E_ + energy] =
                energyHist_[wall][energy];
            bufSE[wall * NBIN_E_ + energy] =
                sputterEnergyHist_[wall][energy];
        }
        for (int mu = 0; mu < NBIN_MU_; ++mu)
        {
            bufA[wall * NBIN_MU_ + mu] = angleHist_[wall][mu];
            bufSA[wall * NBIN_MU_ + mu] =
                sputterAngleHist_[wall][mu];
        }
    }

    auto writeCompressed2D =
        [&](const char *name, const std::vector<double> &values,
            int rows, int columns)
    {
        const hsize_t dims[2] = {
            static_cast<hsize_t>(rows), static_cast<hsize_t>(columns)};
        const hsize_t chunks[2] = {
            static_cast<hsize_t>(std::max(
                1, std::min(rows, chunkRows_))),
            static_cast<hsize_t>(columns)};
        DataSpace space(2, dims);
        DSetCreatPropList properties;
        properties.setChunk(2, chunks);
        if (compressionLevel_ > 0)
            properties.setDeflate(
                static_cast<unsigned int>(compressionLevel_));
        DataSet dataset =
            g.createDataSet(name, PredType::NATIVE_DOUBLE,
                            space, properties);
        dataset.write(values.data(), PredType::NATIVE_DOUBLE);
    };
    writeCompressed2D("energyHist", bufE, NWALL_, NBIN_E_);
    writeCompressed2D("angleHist", bufA, NWALL_, NBIN_MU_);
    writeCompressed2D("sputterEnergyHist", bufSE, NWALL_, NBIN_E_);
    writeCompressed2D("sputterAngleHist", bufSA, NWALL_, NBIN_MU_);
    writeCompressed1D(g, "totalSputter", totalSputter_,
                      PredType::NATIVE_DOUBLE, chunkRows_, compressionLevel_);

    if (!Y_E_.empty() && !Y_A_.empty())
    {
        writeCompressed1D(g, "yield_E_grid", Y_E_,
                          PredType::NATIVE_DOUBLE,
                          chunkRows_, compressionLevel_);
        writeCompressed1D(g, "yield_A_grid", Y_A_,
                          PredType::NATIVE_DOUBLE,
                          chunkRows_, compressionLevel_);
    }

    if (outputLevel_ != WallH5OutputLevel::Full)
        return;

    Group event_group = g.createGroup("events");
    writeCountAttribute(event_group, "count", events_.size());
    std::vector<int> wall_id, surface_type, surface_index, primary_source;
    std::vector<int> primary_species;
    std::vector<int> last_cx_source, last_cx_triangle;
    std::vector<int> last_cx_b2_i, last_cx_b2_j;
    std::vector<unsigned char> has_last_cx;
    std::vector<unsigned char> charged_intermediate_since_last_cx;
    std::vector<std::uint64_t> neutral_neutral_collisions_since_last_cx;
    std::vector<std::uint64_t> neutral_D_collisions_since_last_cx;
    std::vector<std::uint64_t> neutral_D2_collisions_since_last_cx;
    std::vector<double> energy, mu, weight, last_cx_r, last_cx_z;
    std::vector<double> last_cx_energy_before, last_cx_energy_after;
    std::vector<double> last_cx_local_ni, last_cx_local_Ti;
    std::vector<double> path_length, ionization_optical_depth;
    std::vector<double> neutral_neutral_energy_change_since_last_cx;
    std::vector<double> neutral_neutral_abs_energy_change_since_last_cx;
    std::vector<std::uint64_t> surface_interactions_since_last_cx;
    std::vector<std::uint64_t> cx_count, history_id;
    for (const WallImpactEvent &event : events_)
    {
        wall_id.push_back(event.wall_id);
        surface_type.push_back(event.surface_type);
        surface_index.push_back(event.surface_index);
        energy.push_back(event.energy_eV);
        mu.push_back(event.mu);
        weight.push_back(event.weight);
        primary_source.push_back(event.primary_source);
        primary_species.push_back(event.primary_species);
        last_cx_source.push_back(event.last_cx_source);
        has_last_cx.push_back(event.has_last_cx ? 1U : 0U);
        last_cx_triangle.push_back(event.last_cx_triangle);
        last_cx_b2_i.push_back(event.last_cx_b2_i);
        last_cx_b2_j.push_back(event.last_cx_b2_j);
        last_cx_r.push_back(event.last_cx_r);
        last_cx_z.push_back(event.last_cx_z);
        last_cx_energy_before.push_back(
            event.last_cx_energy_before_eV);
        last_cx_energy_after.push_back(
            event.last_cx_energy_after_eV);
        last_cx_local_ni.push_back(event.last_cx_local_ni_m3);
        last_cx_local_Ti.push_back(event.last_cx_local_Ti_eV);
        path_length.push_back(event.path_length_from_last_cx_m);
        ionization_optical_depth.push_back(
            event.ionization_optical_depth_from_last_cx);
        surface_interactions_since_last_cx.push_back(
            event.surface_interactions_since_last_cx);
        charged_intermediate_since_last_cx.push_back(
            event.charged_intermediate_since_last_cx ? 1U : 0U);
        neutral_neutral_collisions_since_last_cx.push_back(
            event.neutral_neutral_collisions_since_last_cx);
        neutral_D_collisions_since_last_cx.push_back(
            event.neutral_D_collisions_since_last_cx);
        neutral_D2_collisions_since_last_cx.push_back(
            event.neutral_D2_collisions_since_last_cx);
        neutral_neutral_energy_change_since_last_cx.push_back(
            event.neutral_neutral_energy_change_since_last_cx_eV);
        neutral_neutral_abs_energy_change_since_last_cx.push_back(
            event.neutral_neutral_abs_energy_change_since_last_cx_eV);
        cx_count.push_back(event.cx_count);
        history_id.push_back(event.history_id);
    }
#define WRITE_EVENT_COLUMN(name, values, type) \
    writeCompressed1D(event_group, name, values, type, chunkRows_, compressionLevel_)
    WRITE_EVENT_COLUMN("wall_id", wall_id, PredType::NATIVE_INT);
    WRITE_EVENT_COLUMN("surface_type", surface_type, PredType::NATIVE_INT);
    WRITE_EVENT_COLUMN("surface_index", surface_index, PredType::NATIVE_INT);
    WRITE_EVENT_COLUMN("energy_eV", energy, PredType::NATIVE_DOUBLE);
    WRITE_EVENT_COLUMN("mu", mu, PredType::NATIVE_DOUBLE);
    WRITE_EVENT_COLUMN("weight", weight, PredType::NATIVE_DOUBLE);
    WRITE_EVENT_COLUMN("primary_source", primary_source, PredType::NATIVE_INT);
    WRITE_EVENT_COLUMN("primary_species", primary_species, PredType::NATIVE_INT);
    WRITE_EVENT_COLUMN("last_cx_source", last_cx_source, PredType::NATIVE_INT);
    WRITE_EVENT_COLUMN("has_last_cx", has_last_cx, PredType::NATIVE_UCHAR);
    WRITE_EVENT_COLUMN("last_cx_triangle", last_cx_triangle, PredType::NATIVE_INT);
    WRITE_EVENT_COLUMN("last_cx_b2_i", last_cx_b2_i, PredType::NATIVE_INT);
    WRITE_EVENT_COLUMN("last_cx_b2_j", last_cx_b2_j, PredType::NATIVE_INT);
    WRITE_EVENT_COLUMN("last_cx_r", last_cx_r, PredType::NATIVE_DOUBLE);
    WRITE_EVENT_COLUMN("last_cx_z", last_cx_z, PredType::NATIVE_DOUBLE);
    WRITE_EVENT_COLUMN("last_cx_energy_before_eV", last_cx_energy_before,
                       PredType::NATIVE_DOUBLE);
    WRITE_EVENT_COLUMN("last_cx_energy_after_eV", last_cx_energy_after,
                       PredType::NATIVE_DOUBLE);
    WRITE_EVENT_COLUMN("last_cx_local_ni_m3", last_cx_local_ni,
                       PredType::NATIVE_DOUBLE);
    WRITE_EVENT_COLUMN("last_cx_local_Ti_eV", last_cx_local_Ti,
                       PredType::NATIVE_DOUBLE);
    WRITE_EVENT_COLUMN("path_length_from_last_cx_m", path_length,
                       PredType::NATIVE_DOUBLE);
    WRITE_EVENT_COLUMN("ionization_optical_depth_from_last_cx",
                       ionization_optical_depth,
                       PredType::NATIVE_DOUBLE);
    WRITE_EVENT_COLUMN("surface_interactions_since_last_cx",
                       surface_interactions_since_last_cx,
                       PredType::NATIVE_UINT64);
    WRITE_EVENT_COLUMN("charged_intermediate_since_last_cx",
                       charged_intermediate_since_last_cx,
                       PredType::NATIVE_UCHAR);
    WRITE_EVENT_COLUMN("neutral_neutral_collisions_since_last_cx",
                       neutral_neutral_collisions_since_last_cx,
                       PredType::NATIVE_UINT64);
    WRITE_EVENT_COLUMN("neutral_D_collisions_since_last_cx",
                       neutral_D_collisions_since_last_cx,
                       PredType::NATIVE_UINT64);
    WRITE_EVENT_COLUMN("neutral_D2_collisions_since_last_cx",
                       neutral_D2_collisions_since_last_cx,
                       PredType::NATIVE_UINT64);
    WRITE_EVENT_COLUMN("neutral_neutral_energy_change_since_last_cx_eV",
                       neutral_neutral_energy_change_since_last_cx,
                       PredType::NATIVE_DOUBLE);
    WRITE_EVENT_COLUMN("neutral_neutral_abs_energy_change_since_last_cx_eV",
                       neutral_neutral_abs_energy_change_since_last_cx,
                       PredType::NATIVE_DOUBLE);
    WRITE_EVENT_COLUMN("cx_count", cx_count, PredType::NATIVE_UINT64);
    WRITE_EVENT_COLUMN("history_id", history_id, PredType::NATIVE_UINT64);
#undef WRITE_EVENT_COLUMN
}

double WallImpactTracker::Y_E(int i)
{
    return Y_E_[i];
}

double WallImpactTracker::Y_A(int i)
{
    return Y_A_[i];
}

double WallImpactTracker::Y_table(int i, int j)
{
    return Y_table_[i * Y_A_.size() + j];
}

double WallImpactTracker::yieldAt(
    double energy_eV, double theta_degrees) const
{
    return interpYield(energy_eV, theta_degrees);
}

bool ThreadLocalWallImpactTracker::init(
    int nWall, int nEbin, double energy_min, double energy_max,
    int nAbin, double mu_min, double mu_max)
{
    std::lock_guard<std::mutex> guard(mutex_);
    nWall_ = nWall;
    nEbin_ = nEbin;
    nAbin_ = nAbin;
    energyMin_ = energy_min;
    energyMax_ = energy_max;
    muMin_ = mu_min;
    muMax_ = mu_max;
    physicalWallCount_ = nWall;
    targetCount_ = 0;
    surfaceMetadata_.clear();
    localTrackers_.clear();
    inited_ = referenceTracker_.init(
        nWall_, nEbin_, energyMin_, energyMax_,
        nAbin_, muMin_, muMax_);
    referenceTracker_.setOutputOptions(
        outputLevel_, chunkRows_, compressionLevel_);
    referenceTracker_.setMCObjective(
        mcObjective_, highEnergyThresholdEV_,
        minimumNonzeroHistories_);
    referenceTracker_.setRunMetadata(runMetadata_);
    yieldTablePath_.clear();
    generation_.fetch_add(1, std::memory_order_release);
    return inited_;
}

void ThreadLocalWallImpactTracker::setSurfaceCounts(
    int physical_wall_count, int target_count)
{
    std::lock_guard<std::mutex> guard(mutex_);
    physicalWallCount_ = physical_wall_count;
    targetCount_ = target_count;
    referenceTracker_.setSurfaceCounts(
        physicalWallCount_, targetCount_);
    for (auto &entry : localTrackers_)
        entry.second->setSurfaceCounts(
            physicalWallCount_, targetCount_);
}

void ThreadLocalWallImpactTracker::setSurfaceMetadata(
    const std::vector<WallSurfaceMetadata> &metadata)
{
    std::lock_guard<std::mutex> guard(mutex_);
    surfaceMetadata_ = metadata;
    referenceTracker_.setSurfaceMetadata(surfaceMetadata_);
    for (auto &entry : localTrackers_)
        entry.second->setSurfaceMetadata(surfaceMetadata_);
}

void ThreadLocalWallImpactTracker::setOutputOptions(
    WallH5OutputLevel level, int chunk_rows, int compression_level)
{
    std::lock_guard<std::mutex> guard(mutex_);
    outputLevel_ = level;
    chunkRows_ = std::max(1, chunk_rows);
    compressionLevel_ = std::max(0, std::min(9, compression_level));
    referenceTracker_.setOutputOptions(
        outputLevel_, chunkRows_, compressionLevel_);
    for (auto &entry : localTrackers_)
        entry.second->setOutputOptions(
            outputLevel_, chunkRows_, compressionLevel_);
}

void ThreadLocalWallImpactTracker::setMCObjective(
    WallMCObjective objective, double high_energy_threshold_eV,
    int minimum_nonzero_histories)
{
    std::lock_guard<std::mutex> guard(mutex_);
    mcObjective_ = objective;
    highEnergyThresholdEV_ =
        std::max(0.0, high_energy_threshold_eV);
    minimumNonzeroHistories_ =
        std::max(0, minimum_nonzero_histories);
    referenceTracker_.setMCObjective(
        mcObjective_, highEnergyThresholdEV_,
        minimumNonzeroHistories_);
    for (auto &entry : localTrackers_)
        entry.second->setMCObjective(
            mcObjective_, highEnergyThresholdEV_,
            minimumNonzeroHistories_);
}

void ThreadLocalWallImpactTracker::setRunMetadata(
    const WallRunMetadata &metadata)
{
    std::lock_guard<std::mutex> guard(mutex_);
    runMetadata_ = metadata;
    referenceTracker_.setRunMetadata(runMetadata_);
    for (auto &entry : localTrackers_)
        entry.second->setRunMetadata(runMetadata_);
}

bool ThreadLocalWallImpactTracker::loadYieldTable(
    const std::string &path)
{
    std::lock_guard<std::mutex> guard(mutex_);
    if (!referenceTracker_.loadYieldTable(path))
        return false;
    for (auto &entry : localTrackers_)
    {
        if (!entry.second->loadYieldTable(path))
            return false;
    }
    yieldTablePath_ = path;
    return true;
}

void ThreadLocalWallImpactTracker::configureTracker(
    WallImpactTracker &tracker) const
{
    if (!inited_)
        throw std::logic_error(
            "ThreadLocalWallImpactTracker used before init");
    if (!tracker.init(
            nWall_, nEbin_, energyMin_, energyMax_,
            nAbin_, muMin_, muMax_))
        throw std::runtime_error(
            "failed to initialize thread-local wall tally");
    tracker.setSurfaceCounts(
        physicalWallCount_, targetCount_);
    if (!surfaceMetadata_.empty())
        tracker.setSurfaceMetadata(surfaceMetadata_);
    tracker.setOutputOptions(
        outputLevel_, chunkRows_, compressionLevel_);
    tracker.setMCObjective(
        mcObjective_, highEnergyThresholdEV_,
        minimumNonzeroHistories_);
    tracker.setRunMetadata(runMetadata_);
    if (!yieldTablePath_.empty() &&
        !tracker.loadYieldTable(yieldTablePath_))
        throw std::runtime_error(
            "failed to initialize thread-local wall yield table");
}

WallImpactTracker &ThreadLocalWallImpactTracker::localTracker() const
{
    using CacheEntry =
        std::pair<std::uint64_t, WallImpactTracker *>;
    static thread_local std::unordered_map<
        const ThreadLocalWallImpactTracker *, CacheEntry>
        cache;
    const std::uint64_t generation =
        generation_.load(std::memory_order_acquire);
    const auto cached = cache.find(this);
    if (cached != cache.end() &&
        cached->second.first == generation)
        return *cached->second.second;

    const std::thread::id thread_id = std::this_thread::get_id();
    std::lock_guard<std::mutex> guard(mutex_);
    const auto existing = localTrackers_.find(thread_id);
    if (existing != localTrackers_.end())
    {
        cache[this] = CacheEntry{generation, existing->second.get()};
        return *existing->second;
    }

    auto tracker = std::make_unique<WallImpactTracker>();
    configureTracker(*tracker);
    WallImpactTracker *result = tracker.get();
    localTrackers_.emplace(thread_id, std::move(tracker));
    cache[this] = CacheEntry{generation, result};
    return *result;
}

void ThreadLocalWallImpactTracker::zero()
{
    std::lock_guard<std::mutex> guard(mutex_);
    for (auto &entry : localTrackers_)
        entry.second->zero();
}

void ThreadLocalWallImpactTracker::beginHistory(
    std::uint64_t history_id, int primary_source, int primary_species)
{
    localTracker().beginHistory(
        history_id, primary_source, primary_species);
}

void ThreadLocalWallImpactTracker::endHistory()
{
    localTracker().endHistory();
}

void ThreadLocalWallImpactTracker::accumulate(
    const WallImpactEvent &event)
{
    localTracker().accumulate(event);
}

void ThreadLocalWallImpactTracker::accumulate(
    int wall_id, double energy_eV, double mu, double weight)
{
    localTracker().accumulate(
        wall_id, energy_eV, mu, weight);
}

WallImpactTracker
ThreadLocalWallImpactTracker::mergedSnapshot() const
{
    std::lock_guard<std::mutex> guard(mutex_);
    WallImpactTracker merged;
    configureTracker(merged);
    for (const auto &entry : localTrackers_)
        merged.merge(*entry.second);
    return merged;
}

void ThreadLocalWallImpactTracker::writeH5(
    const std::string &filename, const std::string &groupname) const
{
    mergedSnapshot().writeH5(filename, groupname);
}

void ThreadLocalWallImpactTracker::writeQoiSummaryCsv(
    const std::string &filename) const
{
    mergedSnapshot().writeQoiSummaryCsv(filename);
}

double ThreadLocalWallImpactTracker::Y_E(int i)
{
    std::lock_guard<std::mutex> guard(mutex_);
    return referenceTracker_.Y_E(i);
}

double ThreadLocalWallImpactTracker::Y_A(int i)
{
    std::lock_guard<std::mutex> guard(mutex_);
    return referenceTracker_.Y_A(i);
}

double ThreadLocalWallImpactTracker::Y_table(int i, int j)
{
    std::lock_guard<std::mutex> guard(mutex_);
    return referenceTracker_.Y_table(i, j);
}

double ThreadLocalWallImpactTracker::yieldAt(
    double energy_eV, double theta_degrees) const
{
    std::lock_guard<std::mutex> guard(mutex_);
    return referenceTracker_.yieldAt(
        energy_eV, theta_degrees);
}

double ThreadLocalWallImpactTracker::lastHistoryScore()
{
    return localTracker().lastHistoryScore();
}

std::uint64_t
ThreadLocalWallImpactTracker::lastHistoryObjectiveEventCount()
{
    return localTracker().lastHistoryObjectiveEventCount();
}

std::uint64_t
ThreadLocalWallImpactTracker::lastHistoryHighEnergyEventCount()
{
    return localTracker().lastHistoryHighEnergyEventCount();
}

double ThreadLocalWallImpactTracker::lastHistoryHighEnergyScore()
{
    return localTracker().lastHistoryHighEnergyScore();
}

double ThreadLocalWallImpactTracker::maxYield() const
{
    std::lock_guard<std::mutex> guard(mutex_);
    return referenceTracker_.maxYield();
}

// cos(theta) for a wall segment in XY-plane and ion velocity (vx, vy)
double cosIncidence(double x1, double y1, double x2, double y2, double vx, double vy)
{
    const double dx = x2 - x1, dy = y2 - y1;
    const double L = std::hypot(dx, dy);
    const double vL = std::hypot(vx, vy);
    if (L == 0.0 || vL == 0.0)
        return 0.0; // 退化情况

    // 单位切向 & 一个单位法向（切向逆时针旋转 90°）
    const double tx = dx / L, ty = dy / L;
    double nx = -ty, ny = tx;

    // 单位速度
    const double vxn = vx / vL, vyn = vy / vL;

    // 选择让粒子“朝向墙”的法向，使 -v·n >= 0
    if (vxn * nx + vyn * ny > 0.0)
    {
        nx = -nx;
        ny = -ny;
    }

    double mu = -(vxn * nx + vyn * ny);      // mu = cos(theta)
    return std::max(0.0, std::min(1.0, mu)); // clamp 到 [0,1]
}

double cosIncidence3D(double x1, double y1, double x2, double y2, double vx, double vy, double vz)
{
    const double vL = std::sqrt(vx * vx + vy * vy + vz * vz);
    if (vL == 0.0)
        return 0.0;
    const double mu2D = cosIncidence(x1, y1, x2, y2, vx, vy);
    const double vL2D = std::hypot(vx, vy);
    // n 在 XY 平面：mu = - (v · n_hat)/|v| = (|v_xy|/|v|) * mu2D
    return (vL2D > 0.0) ? (vL2D / vL) * mu2D : 0.0;
}
