#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <stdexcept>
#include <functional>
#include <string>
#include <utility>
#include <vector>

// First target launches only; a primary sample contributes to exactly one bin.
// Kept outside Particle so branching/copying particles cannot duplicate scores.
class TargetLaunchSpectrum
{
public:
    struct Score
    {
        std::uint64_t events{0};
        double weight{0.};
        double weight_squared{0.};
        double energy_weighted{0.};
        double inward_cosine_weighted{0.};
    };

    TargetLaunchSpectrum()
    {
        edges_.push_back(0.);
        for (int step = 0; step <= 64; ++step)
            edges_.push_back(std::pow(10., -3. + step / 8.));
        // exact cuts at both high-energy thresholds in use (216 eV before 2026-10-19, 220 eV after);
        // the edges are fixed before the settings are read
        edges_.push_back(216.);
        edges_.push_back(220.);
        std::sort(edges_.begin(), edges_.end());
        edges_.push_back(std::numeric_limits<double>::infinity());
    }

    const std::vector<double> &edges() const { return edges_; }
    const std::map<int, std::vector<Score>> &scores() const { return scores_; }
    void clear() { scores_.clear(); }

    std::size_t energyBin(double energy_eV) const
    {
        if (!std::isfinite(energy_eV) || energy_eV < 0.)
            throw std::invalid_argument("Invalid target launch energy");
        return static_cast<std::size_t>(
            std::upper_bound(edges_.begin(), edges_.end(), energy_eV)
            - edges_.begin() - 1);
    }

    void record(int target, double energy_eV, double inward_cosine, double weight)
    {
        const std::size_t bin = energyBin(energy_eV);
        if (target < 0 || !std::isfinite(weight) || weight <= 0. ||
            !std::isfinite(inward_cosine) || std::abs(inward_cosine) > 1. + 1.e-10)
            throw std::invalid_argument("Invalid target launch spectrum score");
        auto &bins = scores_[target];
        if (bins.empty())
            bins.resize(edges_.size() - 1);
        Score &score = bins[bin];
        ++score.events;
        score.weight += weight;
        score.weight_squared += weight * weight;
        score.energy_weighted += weight * energy_eV;
        score.inward_cosine_weighted += weight * inward_cosine;
    }

    void writeCsv(const std::string &path, const std::string &species,
                  int radial_cells, int nuclei_per_particle) const
    {
        writeCsv(path, species, 2 * radial_cells, nuclei_per_particle,
                 [radial_cells](int target) { return std::string(target < radial_cells ? "IT" : "OT"); });
    }

    void writeCsv(const std::string &path, const std::string &species,
                  int target_count, int nuclei_per_particle,
                  const std::function<std::string(int)> &side_name) const
    {
        std::ofstream out(path);
        if (!out)
            throw std::runtime_error("Cannot write target launch spectrum: " + path);
        out << std::setprecision(17)
            << "species,target,side,energy_bin,energy_low_eV,energy_high_eV,"
               "events,represented_weight_s-1,weight_squared_sum_s-2,"
               "energy_weighted_eV_s-1,inward_cosine_weighted_s-1,"
               "nuclei_per_particle,definition\n";
        for (const auto &entry : scores_)
        {
            if (entry.first >= target_count)
                throw std::runtime_error("Target launch index outside geometry");
            for (std::size_t bin = 0; bin < entry.second.size(); ++bin)
            {
                const Score &score = entry.second[bin];
                out << species << ',' << entry.first << ','
                    << side_name(entry.first) << ','
                    << bin << ',' << edges_[bin] << ',' << edges_[bin + 1] << ','
                    << score.events << ',' << score.weight << ','
                    << score.weight_squared << ',' << score.energy_weighted << ','
                    << score.inward_cosine_weighted << ',' << nuclei_per_particle
                    << ",initial_post_surface_pre_volume_collision\n";
            }
        }
        out.close();
        if (!out)
            throw std::runtime_error("Failed writing target launch spectrum: " + path);
    }

private:
    std::vector<double> edges_;
    std::map<int, std::vector<Score>> scores_;
};
