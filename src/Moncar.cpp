#include "Global.h"
#include "AdaptiveHistoryAllocation.h"
#include "DBoundarySource.h"
#include "Particle.h"
#include "RecyclingFlightAllocation.h"
#include <numeric>

namespace
{
enum class HistoryPhase : std::uint64_t
{
    Ordinary = 0,
    Pilot = 1,
    OptimizedProduction = 2,
    Other = 3,
    SourceOnly = 4,
    SourceFirstEvent = 5
};

enum class DSourceFamily
{
    Target,
    Boundary
};

struct DSourceStratum
{
    Particle *particle{nullptr};
    SourceStratum source{SourceStratum::Unknown};
    double source_strength{0.};
    DSourceFamily family{DSourceFamily::Target};
    DBoundarySourceRegion boundary_region{
        DBoundarySourceRegion::PFRSide1};
    PilotHistoryMoments pilot;
    PilotHistoryMoments high_energy_pilot;
    std::uint64_t objective_nonzero_histories{0};
    std::uint64_t high_energy_nonzero_histories{0};
};

int particleSpeciesCode(const Particle *particle)
{
    if (particle == &H)
        return 1;
    if (particle == &H2)
        return 2;
    if (particle == &D)
        return 3;
    if (particle == &D2)
        return 4;
    if (particle == &T)
        return 5;
    if (particle == &T2)
        return 6;
    if (particle == &CD4)
        return 7;
    if (particle == &C)
        return 8;
    if (particle == &Ar)
        return 9;
    return 0;
}

std::uint64_t startHistoryRandomStream(
    const Particle *particle, SourceStratum source,
    std::uint64_t ordinal, HistoryPhase phase)
{
    constexpr std::uint64_t ordinal_mask =
        (1ULL << 44U) - 1ULL;
    const int species = particleSpeciesCode(particle);
    const std::uint64_t history_id =
        (static_cast<std::uint64_t>(phase) << 60U) |
        (static_cast<std::uint64_t>(species & 0xff) << 52U) |
        (static_cast<std::uint64_t>(
             static_cast<int>(source) & 0xff)
         << 44U) |
        (ordinal & ordinal_mask);
    const int sampling_stratum =
        species * 1000 + static_cast<int>(source);
    Tools::SeedHistory(
        RandomSeed, sampling_stratum, history_id);
    return history_id;
}

SourceStratum boundarySourceStratum(int source)
{
    switch (D_BoundarySource.Segment(
                static_cast<std::size_t>(source)).region)
    {
    case DBoundarySourceRegion::PFRSide1:
        return SourceStratum::PFRSide1;
    case DBoundarySourceRegion::PFRSide2:
        return SourceStratum::PFRSide2;
    case DBoundarySourceRegion::OuterSide:
        return SourceStratum::OuterSide;
    }
    return SourceStratum::PlasmaBoundary;
}

SourceStratum boundaryRegionStratum(
    DBoundarySourceRegion region)
{
    switch (region)
    {
    case DBoundarySourceRegion::PFRSide1:
        return SourceStratum::PFRSide1;
    case DBoundarySourceRegion::PFRSide2:
        return SourceStratum::PFRSide2;
    case DBoundarySourceRegion::OuterSide:
        return SourceStratum::OuterSide;
    }
    return SourceStratum::PlasmaBoundary;
}

SourceStratum targetSourceStratum(int target)
{
    const std::string side = TargetSideName(target);
    return side == "IT" ? SourceStratum::IT
         : side == "OT" ? SourceStratum::OT
                        : SourceStratum::MCW;
}

std::vector<DSourceStratum> makeDTargetStrata()
{
    std::vector<DSourceStratum> strata = {
        {&D, SourceStratum::IT,
         D.RecycledSourceSum(SourceStratum::IT)},
        {&D, SourceStratum::OT,
         D.RecycledSourceSum(SourceStratum::OT)},
        {&D2, SourceStratum::IT,
         D2.RecycledSourceSum(SourceStratum::IT)},
        {&D2, SourceStratum::OT,
         D2.RecycledSourceSum(SourceStratum::OT)}};
    if (WideGridMode)
    {
        // wide-grid wall faces (B2 labels 3..12) recycle like the targets
        strata.push_back({&D, SourceStratum::MCW,
                          D.RecycledSourceSum(SourceStratum::MCW)});
        strata.push_back({&D2, SourceStratum::MCW,
                          D2.RecycledSourceSum(SourceStratum::MCW)});
    }
    return strata;
}

std::vector<DSourceStratum> makeDBoundaryStrata()
{
    std::vector<DSourceStratum> strata;
    for (DBoundarySourceRegion region :
         {DBoundarySourceRegion::PFRSide1,
          DBoundarySourceRegion::PFRSide2,
          DBoundarySourceRegion::OuterSide})
    {
        const SourceStratum source = boundaryRegionStratum(region);
        strata.push_back(
            {&D, source, D_BoundarySource.DSourceSum(region),
             DSourceFamily::Boundary, region});
        strata.push_back(
            {&D2, source, D_BoundarySource.D2SourceSum(region),
             DSourceFamily::Boundary, region});
    }
    return strata;
}

std::vector<DSourceStratum> makeDAdaptiveStrata()
{
    std::vector<DSourceStratum> strata;
    if (K_Recyc)
        strata = makeDTargetStrata();
    if (K_DBoundarySource)
    {
        std::vector<DSourceStratum> boundary = makeDBoundaryStrata();
        strata.insert(strata.end(), boundary.begin(), boundary.end());
    }
    return strata;
}

const char *sourceFamilyName(DSourceFamily family)
{
    return family == DSourceFamily::Target
               ? "target"
               : "plasma_boundary";
}

void runDSourceStratum(
    DSourceStratum &stratum, int histories, bool collect_pilot,
    HistoryPhase phase)
{
    if (histories <= 0 || !(stratum.source_strength > 0.))
        return;
    const double represented_particles =
        stratum.source_strength / static_cast<double>(histories);
    if (stratum.family == DSourceFamily::Target)
        stratum.particle->SetRecycledHistoryWeight(
            represented_particles);
    stratum.particle->BeginDeferredFlightStats(represented_particles);
    for (int history = 1; history <= histories; ++history)
    {
        const std::uint64_t ordinal =
            collect_pilot
                ? stratum.pilot.count + 1
                : static_cast<std::uint64_t>(history);
        const std::uint64_t history_id =
            startHistoryRandomStream(
                stratum.particle, stratum.source,
                ordinal, phase);
        P = stratum.particle;
        int launch_index = -1;
        if (stratum.family == DSourceFamily::Target)
        {
            launch_index =
                stratum.particle->sampleRecycledTarget(
                    stratum.source);
            P->Init(1, launch_index);
        }
        else
        {
            launch_index =
                stratum.particle == &D
                    ? D_BoundarySource.SampleDSource(
                          stratum.boundary_region)
                    : D_BoundarySource.SampleD2Source(
                          stratum.boundary_region);
            P->InitDBoundarySource(
                launch_index, represented_particles);
        }
        flight(launch_index, history, history_id);
        if (collect_pilot)
        {
            stratum.pilot.add(
                D_W_sputtered.lastHistoryScore() / represented_particles);
            stratum.high_energy_pilot.add(
                D_W_sputtered.lastHistoryHighEnergyScore() /
                represented_particles);
            if (D_W_sputtered.lastHistoryObjectiveEventCount() > 0)
                ++stratum.objective_nonzero_histories;
            if (D_W_sputtered.lastHistoryHighEnergyEventCount() > 0)
                ++stratum.high_energy_nonzero_histories;
        }
    }
    stratum.particle->EndDeferredFlightStats();
}

void runOptimizedDSourceHistories()
{
    // Conservative per-stratum protection keeps a multi-case rare-event scan
    // from depending on a post-hoc retry of an unlucky production sample.
    constexpr double pilot_probability_confidence = 0.9999;
    constexpr double pilot_one_sided_normal_quantile =
        3.719016485455709;
    constexpr double production_support_confidence = 0.9999;
    std::vector<DSourceStratum> strata = makeDAdaptiveStrata();

    std::vector<double> strengths;
    strengths.reserve(strata.size());
    for (const DSourceStratum &stratum : strata)
        strengths.push_back(stratum.source_strength);

    std::vector<int> pilot_allocation =
        AllocateStratifiedHistories(
            strengths, {}, std::max(0, MCPilotHistories), 2, false);
    int pilot_histories_used =
        std::accumulate(
            pilot_allocation.begin(), pilot_allocation.end(), 0);
    const bool has_pilot = pilot_histories_used > 0;
    if (has_pilot)
    {
        std::cout << "Optimized MC pilot D-source histories:";
        for (std::size_t index = 0; index < strata.size(); ++index)
        {
            std::cout << ' ' << strata[index].particle->name() << '/'
                      << sourceStratumName(strata[index].source) << '='
                      << pilot_allocation[index];
            runDSourceStratum(
                strata[index], pilot_allocation[index], true,
                HistoryPhase::Pilot);
        }
        std::cout << std::endl;

        while (pilot_histories_used < MCMaxPilotHistories)
        {
            std::vector<double> unresolved_deficits(
                strata.size(), 0.0);
            bool unresolved = false;
            for (std::size_t index = 0; index < strata.size(); ++index)
            {
                if (strata[index].source_strength > 0. &&
                    PilotNeedsExpansion(
                        strata[index].objective_nonzero_histories,
                        strata[index].high_energy_nonzero_histories,
                        MCMinPilotNonzero))
                {
                    unresolved = true;
                    unresolved_deficits[index] =
                        PilotExpansionDeficit(
                            strata[index].objective_nonzero_histories,
                            strata[index].high_energy_nonzero_histories,
                            MCMinPilotNonzero);
                }
            }
            if (!unresolved)
                break;

            const int remaining =
                MCMaxPilotHistories - pilot_histories_used;
            const int batch_size = std::min(
                remaining,
                std::max(1000, std::max(1, pilot_histories_used)));
            if (!CanAllocateOnePerActiveStratum(
                    unresolved_deficits, batch_size))
            {
                std::cout
                    << "Pilot cap leaves fewer histories than unresolved "
                       "strata; stopping expansion with those strata marked "
                       "under-resolved."
                    << std::endl;
                break;
            }
            const std::vector<int> extra =
                AllocateStratifiedHistories(
                    unresolved_deficits, {}, batch_size, 1, false);
            const int added =
                std::accumulate(extra.begin(), extra.end(), 0);
            if (added <= 0)
                break;
            std::cout << "Expanded rare-event pilot:";
            for (std::size_t index = 0; index < strata.size(); ++index)
            {
                if (extra[index] <= 0)
                    continue;
                std::cout << ' ' << strata[index].particle->name() << '/'
                          << sourceStratumName(strata[index].source)
                          << "+=" << extra[index];
                runDSourceStratum(
                    strata[index], extra[index], true,
                    HistoryPhase::Pilot);
            }
            std::cout << std::endl;
            pilot_histories_used += added;
        }

        // Pilot histories estimate response variance only. They are removed
        // before the production estimator is accumulated.
        D.Clear();
        D2.Clear();
        D_W_sputtered.zero();
    }

    std::vector<double> sigma;
    sigma.reserve(strata.size());
    for (const DSourceStratum &stratum : strata)
    {
        const bool under_resolved =
            stratum.source_strength > 0. &&
            PilotNeedsExpansion(
                stratum.objective_nonzero_histories,
                stratum.high_energy_nonzero_histories,
                MCMinPilotNonzero);
        const double rule_of_three_probability =
            stratum.pilot.count > 0
                ? std::min(
                      0.5,
                      3.0 / static_cast<double>(stratum.pilot.count))
                : 0.5;
        const double rare_event_floor =
            D_W_sputtered.maxYield() *
            std::sqrt(
                std::max(
                    0.0,
                    rule_of_three_probability *
                        (1.0 - rule_of_three_probability)));
        const double high_energy_proxy_sigma =
            D_W_sputtered.maxYield() *
            stratum.high_energy_pilot.standardDeviation();
        sigma.push_back(
            SelectPilotAllocationSigma(
                stratum.pilot.standardDeviation(),
                high_energy_proxy_sigma,
                under_resolved,
                std::max(MCVarianceFloor, rare_event_floor)));
    }
    const int production_budget =
        (K_Recyc ? numPar_flight_Target : 0) +
        (K_DBoundarySource ? numPar_flight_DBoundary : 0);
    std::vector<int> production_minimum(strata.size(), 0);
    std::vector<double> pilot_probability_lower(strata.size(), 0.0);
    for (std::size_t index = 0; index < strata.size(); ++index)
    {
        if (!(strata[index].source_strength > 0.))
            continue;
        pilot_probability_lower[index] = WilsonLowerProbability(
            strata[index].objective_nonzero_histories,
            strata[index].pilot.count,
            pilot_one_sided_normal_quantile);
        production_minimum[index] = ProductionSupportHistoryFloor(
            strata[index].pilot.count,
            strata[index].objective_nonzero_histories,
            MCMinProductionNonzero, MCMinHistoriesPerStratum,
            production_budget, pilot_one_sided_normal_quantile,
            production_support_confidence);
        if (production_minimum[index] > production_budget)
        {
            // A stratum whose expanded pilot still scores no objective event cannot be given a
            // supported nonzero-history floor. That is a statement about this stratum (PFR-born
            // neutrals contribute no first-wall W once they can no longer leak into the main
            // chamber), not a failure: give it the per-stratum floor, keep it flagged as
            // under-resolved, and let the variance-aware allocation place the rest of the budget.
            std::cout << "Stratum " << index << " ("
                      << sourceStratumName(strata[index].source)
                      << ") has no nonzero objective pilot history; using the per-stratum floor "
                      << MCMinHistoriesPerStratum
                      << " instead of a supported production minimum" << std::endl;
            production_minimum[index] =
                std::min(std::max(0, MCMinHistoriesPerStratum), production_budget);
        }
    }
    const long long minimum_sum = std::accumulate(
        production_minimum.begin(), production_minimum.end(), 0LL);
    if (minimum_sum > production_budget)
    {
        // The per-stratum floors cannot all be met at this budget. Scale them down together so
        // that their relative sizes, and the variance-aware allocation of the remainder, are
        // preserved instead of failing the run.
        std::cout << "Stratum minima " << minimum_sum << " exceed the production budget "
                  << production_budget << "; scaling every minimum by "
                  << static_cast<double>(production_budget) / static_cast<double>(minimum_sum)
                  << std::endl;
        for (int &minimum : production_minimum)
            minimum = static_cast<int>(
                static_cast<double>(minimum) * static_cast<double>(production_budget) /
                static_cast<double>(minimum_sum));
    }
    const std::vector<int> production_allocation =
        AllocateStratifiedHistories(
            strengths, sigma, production_budget,
            production_minimum, true);

    std::ofstream allocation_report(
        Outputpath + "D_target_mc_allocation.csv");
    allocation_report
        << "mode,qoi,source_family,primary_species,primary_source,"
           "source_strength_s-1,"
           "pilot_histories,pilot_nonzero_qoi_histories,"
           "pilot_high_energy_nonzero_histories,"
           "pilot_mean_response_per_source_particle,"
           "pilot_sigma_response_per_source_particle,"
           "pilot_high_energy_mean_per_source_particle,"
           "pilot_high_energy_sigma_per_source_particle,"
           "allocation_sigma_per_source_particle,"
           "pilot_under_resolved,"
           "pilot_probability_confidence,"
           "pilot_objective_probability_lower,"
           "production_support_confidence,"
           "production_history_floor,production_histories\n";
    allocation_report << std::scientific << std::setprecision(12);

    std::cout << "Optimized MC production D-source histories:";
    for (std::size_t index = 0; index < strata.size(); ++index)
    {
        const double pilot_mean =
            strata[index].pilot.count > 0
                ? strata[index].pilot.sum /
                      static_cast<double>(strata[index].pilot.count)
                : 0.;
        const double high_energy_mean =
            strata[index].high_energy_pilot.count > 0
                ? strata[index].high_energy_pilot.sum /
                      static_cast<double>(
                          strata[index].high_energy_pilot.count)
                : 0.;
        const bool under_resolved =
            strata[index].source_strength > 0. &&
            PilotNeedsExpansion(
                strata[index].objective_nonzero_histories,
                strata[index].high_energy_nonzero_histories,
                MCMinPilotNonzero);
        std::cout << ' ' << strata[index].particle->name() << '/'
                  << sourceStratumName(strata[index].source) << '='
                  << production_allocation[index]
                  << "(sigma=" << sigma[index] << ')';
        if (allocation_report)
            allocation_report
                << "optimized," << MCObjective << ','
                << sourceFamilyName(strata[index].family) << ','
                << strata[index].particle->name() << ','
                << sourceStratumName(strata[index].source) << ','
                << strata[index].source_strength << ','
                << strata[index].pilot.count << ','
                << strata[index].objective_nonzero_histories << ','
                << strata[index].high_energy_nonzero_histories << ','
                << pilot_mean << ','
                << strata[index].pilot.standardDeviation() << ','
                << high_energy_mean << ','
                << strata[index].high_energy_pilot.standardDeviation()
                << ',' << sigma[index] << ','
                << (under_resolved ? 1 : 0) << ','
                << pilot_probability_confidence << ','
                << pilot_probability_lower[index] << ','
                << production_support_confidence << ','
                << production_minimum[index] << ','
                << production_allocation[index]
                << '\n';
        runDSourceStratum(
            strata[index], production_allocation[index], false,
            HistoryPhase::OptimizedProduction);
    }
    std::cout << std::endl;
}

void runOrdinaryDTargetHistories()
{
    std::vector<DSourceStratum> strata = makeDTargetStrata();
    std::vector<double> atomic_equivalent_strength;
    atomic_equivalent_strength.reserve(strata.size());
    for (const DSourceStratum &stratum : strata)
        atomic_equivalent_strength.push_back(
            stratum.particle == &D2
                ? 2.0 * stratum.source_strength
                : stratum.source_strength);
    const std::vector<int> allocation =
        AllocateStratifiedHistories(
            atomic_equivalent_strength, {}, numPar_flight_Target,
            1, false);

    std::ofstream report(Outputpath + "D_target_mc_allocation.csv");
    report
        << "mode,qoi,source_family,primary_species,primary_source,"
           "source_strength_s-1,"
           "pilot_histories,pilot_nonzero_qoi_histories,"
           "pilot_high_energy_nonzero_histories,"
           "pilot_mean_response_per_source_particle,"
           "pilot_sigma_response_per_source_particle,"
           "pilot_high_energy_mean_per_source_particle,"
           "pilot_high_energy_sigma_per_source_particle,"
           "allocation_sigma_per_source_particle,"
           "pilot_under_resolved,production_histories\n";
    report << std::scientific << std::setprecision(12);
    for (std::size_t index = 0; index < strata.size(); ++index)
    {
        report << "ordinary," << MCObjective << ",target,"
               << strata[index].particle->name() << ','
               << sourceStratumName(strata[index].source) << ','
               << strata[index].source_strength
               << ",0,0,0,0,0,0,0,0,0,"
               << allocation[index] << '\n';
        runDSourceStratum(
            strata[index], allocation[index], false,
            HistoryPhase::Ordinary);
    }
}

std::vector<int> equalGroupBudgets(int total, int groups)
{
    if (groups <= 0)
        return {};
    std::vector<int> budgets(
        static_cast<std::size_t>(groups), std::max(0, total) / groups);
    for (int index = 0; index < std::max(0, total) % groups; ++index)
        ++budgets[static_cast<std::size_t>(index)];
    return budgets;
}

void runFixedEireneDSourceHistories()
{
    std::vector<DSourceStratum> strata;
    if (K_Recyc)
    {
        std::vector<DSourceStratum> target = makeDTargetStrata();
        strata.insert(strata.end(), target.begin(), target.end());
    }
    if (K_DBoundarySource)
    {
        std::vector<DSourceStratum> boundary = makeDBoundaryStrata();
        strata.insert(strata.end(), boundary.begin(), boundary.end());
    }

    std::ofstream allocation_report(
        Outputpath + "D_target_mc_allocation.csv");
    allocation_report
        << "mode,qoi,source_family,primary_species,primary_source,"
           "source_strength_s-1,"
           "pilot_histories,pilot_nonzero_qoi_histories,"
           "pilot_high_energy_nonzero_histories,"
           "pilot_mean_response_per_source_particle,"
           "pilot_sigma_response_per_source_particle,"
           "pilot_high_energy_mean_per_source_particle,"
           "pilot_high_energy_sigma_per_source_particle,"
           "allocation_sigma_per_source_particle,"
           "pilot_under_resolved,production_histories\n";
    allocation_report << std::scientific << std::setprecision(12);

    std::ofstream budget_report(
        Outputpath + "fixed_eirene_history_budget.csv");
    budget_report
        << "eirene_stratum,nt_source_group,requested_histories,"
           "allocated_histories\n";

    const std::vector<int> target_budgets =
        equalGroupBudgets(K_Recyc ? numPar_flight_Target : 0, WideGridMode ? 3 : 2);
    const std::vector<int> boundary_budgets =
        equalGroupBudgets(
            K_DBoundarySource ? numPar_flight_DBoundary : 0, 3);

    const auto run_group = [&](int eirene_stratum,
                               const char *group_name,
                               DSourceFamily family,
                               SourceStratum source,
                               int requested_histories)
    {
        std::vector<std::size_t> indices;
        std::vector<double> strengths;
        for (std::size_t index = 0; index < strata.size(); ++index)
        {
            if (strata[index].family != family ||
                strata[index].source != source)
                continue;
            indices.push_back(index);
            strengths.push_back(
                strata[index].particle == &D2
                    ? 2.0 * strata[index].source_strength
                    : strata[index].source_strength);
        }
        if (requested_histories > 0 &&
            std::accumulate(strengths.begin(), strengths.end(), 0.0) <= 0.0)
            throw std::runtime_error(
                std::string("fixed EIRENE source group has no positive source: ") +
                group_name);
        const std::vector<int> allocation =
            AllocateStratifiedHistories(
                strengths, {}, requested_histories, 1, false);
        const int allocated =
            std::accumulate(allocation.begin(), allocation.end(), 0);
        if (allocated != requested_histories)
            throw std::runtime_error(
                std::string("fixed EIRENE source allocation mismatch: ") +
                group_name);
        budget_report << eirene_stratum << ',' << group_name << ','
                      << requested_histories << ',' << allocated << '\n';
        for (std::size_t local = 0; local < indices.size(); ++local)
        {
            DSourceStratum &stratum = strata[indices[local]];
            allocation_report
                << "eirene_fixed," << MCObjective << ','
                << sourceFamilyName(stratum.family) << ','
                << stratum.particle->name() << ','
                << sourceStratumName(stratum.source) << ','
                << stratum.source_strength
                << ",0,0,0,0,0,0,0,0,0,"
                << allocation[local] << '\n';
            runDSourceStratum(
                stratum, allocation[local], false,
                HistoryPhase::Ordinary);
        }
    };

    if (K_Recyc)
    {
        run_group(
            1, "target_IT", DSourceFamily::Target,
            SourceStratum::IT, target_budgets[0]);
        run_group(
            2, "target_OT", DSourceFamily::Target,
            SourceStratum::OT, target_budgets[1]);
        if (WideGridMode)
            run_group(
                0, "wall_faces_MCW", DSourceFamily::Target,
                SourceStratum::MCW, target_budgets[2]);
    }
    if (K_DBoundarySource)
    {
        run_group(
            3, "boundary_PFRSide1", DSourceFamily::Boundary,
            SourceStratum::PFRSide1, boundary_budgets[0]);
        run_group(
            4, "boundary_PFRSide2", DSourceFamily::Boundary,
            SourceStratum::PFRSide2, boundary_budgets[1]);
        run_group(
            5, "boundary_OuterSide", DSourceFamily::Boundary,
            SourceStratum::OuterSide, boundary_budgets[2]);
    }
    budget_report << "6,recombination," << numPar_flight << ','
                  << numPar_flight << '\n';
}
}

void FinalizeConservationTallies()
{
    if (!K_D)
        return;
    D.Stat(2);
    D2.Stat(2);
    if (MeshMode == 3)
    {
        D.Stat_Tri(2);
        D2.Stat_Tri(2);
    }
}

void SampleDTargetSourcesOnly(int histories_per_stratum)
{
    if (histories_per_stratum <= 0 || !K_D || !K_Recyc || MeshMode != 3)
        throw std::runtime_error("Target source-only mode requires K_D=1, K_Recyc=1, MeshMode=3 and positive samples");
    D.Clear();
    D2.Clear();
    std::ofstream inventory(Outputpath + "target_source_sampling_inventory.csv");
    if (!inventory)
        throw std::runtime_error("Cannot write target source sampling inventory");
    inventory << std::setprecision(17)
              << "species,side,source_strength_s-1,nuclei_per_particle,independent_samples,weight_per_sample_s-1\n";
    for (const auto &stratum : makeDTargetStrata())
    {
        const int samples = stratum.source_strength > 0. ? histories_per_stratum : 0;
        const double weight = samples > 0 ? stratum.source_strength / samples : 0.;
        inventory << (stratum.particle == &D ? "D" : "D2") << ','
                  << sourceStratumName(stratum.source) << ','
                  << stratum.source_strength << ',' << (stratum.particle == &D ? 1 : 2)
                  << ',' << samples << ',' << weight << '\n';
        if (samples == 0)
            continue;
        P = stratum.particle;
        P->SetRecycledHistoryWeight(weight);
        P->BeginDeferredFlightStats(weight);
        for (int sample = 0; sample < samples; ++sample)
        {
            startHistoryRandomStream(P, stratum.source, sample + 1, HistoryPhase::SourceOnly);
            P->Init(1, P->sampleRecycledTarget(stratum.source));
        }
        // No flight(), reactions, wall impacts or descendant histories are run.
        P->EndDeferredFlightStats();
    }
    inventory.close();
    if (!inventory)
        throw std::runtime_error("Failed writing target source sampling inventory");
}

void SampleDSourceFirstEvents(int histories_per_stratum, bool cx_probe, bool cx_pair, int replicates)
{
    D.Clear();
    D2.Clear();
    std::ofstream out(Outputpath + "source_first_events_D.csv");
    std::ofstream inventory(Outputpath + "source_first_event_inventory.csv");
    std::ofstream probe;
    std::ofstream paired;
    if (cx_pair)
    {
        paired.open(Outputpath + "cx_sampling_pair.csv");
        if (!paired) throw std::runtime_error("Cannot write paired CX output");
        paired << std::setprecision(17)
               << "history_id,source,replicate,mode,weight_s-1,primary_weight_s-1,R_birth_m,Z_birth_m,"
               << "triangle,b2_i,b2_j,Ti_eV,Te_eV,ni_m-3,ne_m-3,"
               << "vR_before,vZ_before,vPhi_before,vR_birth,vZ_birth,vPhi_birth,"
               << "E_birth_eV,proposals,fate,event_R_m,event_Z_m,surface_type,surface_index,theta_deg,yield_W\n";
    }
    if (cx_probe)
    {
        probe.open(Outputpath + "cx_first_fate_probe.csv");
        if (!probe) throw std::runtime_error("Cannot write CX probe output");
        probe << std::setprecision(17)
              << "history_id,source,weight_s-1,E_birth_eV,R_birth_m,Z_birth_m,"
              << "triangle,b2_i,b2_j,Ti_eV,Te_eV,ni_m-3,ne_m-3,"
              << "vR_before,vZ_before,vPhi_before,vR_after,vZ_after,vPhi_after,"
              << "uR,uZ,uPhi,nu_CX_birth,nu_ion_birth,H_fate,boundary_fate,"
              << "L_CX,L_ion,L_survival,P_CX,P_ion,P_survival,"
              << "plasma_seconds,tau_CX,tau_ion\n";
    }
    if (!out || !inventory)
        throw std::runtime_error("Cannot write source first-event output");
    out << std::setprecision(17)
        << "history_id,source,launch_index,weight_s-1,E0_eV,R0_m,Z0_m,"
        << "vR0_m_s,vZ0_m_s,vPhi0_m_s,fate,event_R_m,event_Z_m,triangle,"
        << "b2_i,b2_j,Ti_eV,Te_eV,ne_m-3,ni_m-3,nu_CX_s-1,nu_ion_s-1,"
        << "E_before_eV,E_after_CX_eV,vR_after_m_s,vZ_after_m_s,vPhi_after_m_s,"
        << "surface_type,surface_index\n";
    inventory << std::setprecision(17)
              << "source,source_strength_s-1,samples,weight_per_sample_s-1\n";
    for (const auto &stratum : makeDAdaptiveStrata())
    {
        if (stratum.particle != &D)
            continue;
        const int count = stratum.source_strength > 0. ? histories_per_stratum : 0;
        const double weight = count > 0 ? stratum.source_strength / count : 0.;
        inventory << sourceStratumName(stratum.source) << ','
                  << stratum.source_strength << ',' << count << ',' << weight << '\n';
        if (count == 0)
            continue;
        D.SetRecycledHistoryWeight(weight);
        D.BeginDeferredFlightStats(weight);
        for (int sample = 1; sample <= count; ++sample)
        {
            const auto id = startHistoryRandomStream(
                &D, stratum.source, sample, HistoryPhase::SourceFirstEvent);
            P = &D;
            int launch_index;
            if (stratum.family == DSourceFamily::Target)
            {
                launch_index = D.sampleRecycledTarget(stratum.source);
                D.Init(1, launch_index);
            }
            else
            {
                launch_index = D_BoundarySource.SampleDSource(stratum.boundary_region);
                D.InitDBoundarySource(launch_index, weight);
            }
            D.BeginPrimaryHistory(id);
            Num_Reflect = 0;
            Num_Reflect_Core = 0;
            out << id << ',' << sourceStratumName(stratum.source) << ','
                << launch_index << ',' << weight << ',' << 1.5 * D.Tn() << ','
                << D.X(0) << ',' << D.X(1) << ',' << D.V(0) << ','
                << D.V(1) << ',' << D.V(2) << ',';
            D.WriteInitialDFlightEvent(out, cx_probe ? &probe : nullptr,
                                      cx_pair ? &paired : nullptr, replicates);
        }
        D.EndDeferredFlightStats();
        std::cout << "Source first-event: " << sourceStratumName(stratum.source)
                  << " " << count << " histories complete\n";
    }
    out.close();
    inventory.close();
    if (cx_pair)
    {
        paired.close();
        if (!paired) throw std::runtime_error("Failed writing paired CX output");
    }
    if (cx_probe)
    {
        probe.close();
        if (!probe) throw std::runtime_error("Failed writing CX probe output");
    }
    if (!out || !inventory)
        throw std::runtime_error("Failed writing source first-event output");
}

void Moncar()
{
    if (HistoryThreads != 1)
        throw std::runtime_error(
            "HistoryThreads > 1 is not yet safe: Particle D/D2, P, "
            "InterscePoint, NumPar_now, and collision/density tallies still "
            "share mutable transport state. Wall-impact tallies are already "
            "thread-local, but transport histories must remain serial until "
            "ParticleHistoryContext isolation is complete.");

    if (K_H)
    {
        H.Clear();
        H2.Clear();
    }
    if (K_D)
    {
        D.Clear();
        D2.Clear();
    }
    if (K_T)
    {
        T.Clear();
        T2.Clear();
    }
    if (K_Methane)
    {
        CD4.Clear();
        CD3.Clear();
        CD2.Clear();
        CD1.Clear();
    }
    if (K_Methane || K_C)
    {
        C.Clear();
    }
    if (K_Ar)
    {
        Ar.Clear();
    }

    if (K_Recyc)
    {
        if (K_H)
        {
            const auto recycling_flights = AllocateRecyclingFlights(
                H.RecycledSourceSum(), H2.RecycledSourceSum(), numPar_flight_Target);
            if (H.RecycledSourceSum() > 0.)
            {
                H.BeginDeferredFlightStats(H.NumPar_Target());
                for (int j = 1; j <= recycling_flights.first; j++)
                {
                    startHistoryRandomStream(
                        &H, SourceStratum::Unknown, j,
                        HistoryPhase::Ordinary);
                    const int target = H.sampleRecycledTarget();
                    const SourceStratum source_stratum =
                        targetSourceStratum(target);
                    const std::uint64_t history_id =
                        startHistoryRandomStream(
                            &H, source_stratum, j,
                            HistoryPhase::Ordinary);
                    P = &H;
                    P->Init(1, target);
                    flight(target, j, history_id);
                }
                H.EndDeferredFlightStats();
            }

            if (H2.RecycledSourceSum() > 0.)
            {
                H2.BeginDeferredFlightStats(H2.NumPar_Target());
                for (int j = 1; j <= recycling_flights.second; j++)
                {
                    startHistoryRandomStream(
                        &H2, SourceStratum::Unknown, j,
                        HistoryPhase::Ordinary);
                    const int target = H2.sampleRecycledTarget();
                    const SourceStratum source_stratum =
                        targetSourceStratum(target);
                    const std::uint64_t history_id =
                        startHistoryRandomStream(
                            &H2, source_stratum, j,
                            HistoryPhase::Ordinary);
                    P = &H2;
                    P->Init(1, target);
                    flight(target, j, history_id);
                }
                H2.EndDeferredFlightStats();
            }
        }
        if (K_D)
        {
            if (MCMode == 0)
                runOrdinaryDTargetHistories();
        }
        if (K_T)
        {
            const auto recycling_flights = AllocateRecyclingFlights(
                T.RecycledSourceSum(), T2.RecycledSourceSum(), numPar_flight_Target);
            if (T.RecycledSourceSum() > 0.)
            {
                T.BeginDeferredFlightStats(T.NumPar_Target());
                for (int j = 1; j <= recycling_flights.first; j++)
                {
                    startHistoryRandomStream(
                        &T, SourceStratum::Unknown, j,
                        HistoryPhase::Ordinary);
                    const int target = T.sampleRecycledTarget();
                    const SourceStratum source_stratum =
                        targetSourceStratum(target);
                    const std::uint64_t history_id =
                        startHistoryRandomStream(
                            &T, source_stratum, j,
                            HistoryPhase::Ordinary);
                    P = &T;
                    P->Init(1, target);
                    flight(target, j, history_id);
                }
                T.EndDeferredFlightStats();
            }

            if (T2.RecycledSourceSum() > 0.)
            {
                T2.BeginDeferredFlightStats(T2.NumPar_Target());
                for (int j = 1; j <= recycling_flights.second; j++)
                {
                    startHistoryRandomStream(
                        &T2, SourceStratum::Unknown, j,
                        HistoryPhase::Ordinary);
                    const int target = T2.sampleRecycledTarget();
                    const SourceStratum source_stratum =
                        targetSourceStratum(target);
                    const std::uint64_t history_id =
                        startHistoryRandomStream(
                            &T2, source_stratum, j,
                            HistoryPhase::Ordinary);
                    P = &T2;
                    P->Init(1, target);
                    flight(target, j, history_id);
                }
                T2.EndDeferredFlightStats();
            }
        }
    }

    if (K_D && MCMode == 1 &&
        (K_Recyc || K_DBoundarySource))
        runOptimizedDSourceHistories();

    if (K_D && MCMode == 2 &&
        (K_Recyc || K_DBoundarySource))
        runFixedEireneDSourceHistories();

    if (K_D && K_DBoundarySource && MCMode == 0)
    {
        const auto boundary_flights = AllocateRecyclingFlights(
            D_BoundarySource.DSourceSum(),
            D_BoundarySource.D2SourceSum(),
            numPar_flight_DBoundary);
        if (D_BoundarySource.DSourceSum() > 0. && boundary_flights.first > 0)
        {
            const double represented_particles =
                D_BoundarySource.DSourceSum() / boundary_flights.first;
            D.BeginDeferredFlightStats(represented_particles);
            for (int history = 1; history <= boundary_flights.first; ++history)
            {
                startHistoryRandomStream(
                    &D, SourceStratum::PlasmaBoundary, history,
                    HistoryPhase::Other);
                const int source = D_BoundarySource.SampleDSource();
                const std::uint64_t history_id =
                    startHistoryRandomStream(
                        &D, boundarySourceStratum(source), history,
                        HistoryPhase::Other);
                P = &D;
                P->InitDBoundarySource(source, represented_particles);
                flight(source, history, history_id);
            }
            D.EndDeferredFlightStats();
        }
        if (D_BoundarySource.D2SourceSum() > 0. && boundary_flights.second > 0)
        {
            const double represented_particles =
                D_BoundarySource.D2SourceSum() / boundary_flights.second;
            D2.BeginDeferredFlightStats(represented_particles);
            for (int history = 1; history <= boundary_flights.second; ++history)
            {
                startHistoryRandomStream(
                    &D2, SourceStratum::PlasmaBoundary, history,
                    HistoryPhase::Other);
                const int source = D_BoundarySource.SampleD2Source();
                const std::uint64_t history_id =
                    startHistoryRandomStream(
                        &D2, boundarySourceStratum(source), history,
                        HistoryPhase::Other);
                P = &D2;
                P->InitDBoundarySource(source, represented_particles);
                flight(source, history, history_id);
            }
            D2.EndDeferredFlightStats();
        }
    }

    /// neutral particle transport from Recom and Grid
    if (K_Rec)
    {
        if (K_H && H.RecombinSourceSum() > 0.)
        {
            H.BeginDeferredFlightStats(H.NumPar_Grid());
            for (int k = 1; k <= numPar_flight; k++)
            {
                const std::uint64_t history_id =
                    startHistoryRandomStream(
                        &H, SourceStratum::Recombination, k,
                        HistoryPhase::Other);
                const int source = H.sampleRecombinCell();
                P = &H;
                P->Init(4, source);
                flight(source, k, history_id);
            }
            H.EndDeferredFlightStats();
        }
        if (K_D && D.RecombinSourceSum() > 0.)
        {
            D.BeginDeferredFlightStats(D.NumPar_Grid());
            for (int k = 1; k <= numPar_flight; k++)
            {
                const std::uint64_t history_id =
                    startHistoryRandomStream(
                        &D, SourceStratum::Recombination, k,
                        HistoryPhase::Other);
                const int source = D.sampleRecombinCell();
                P = &D;
                P->Init(4, source);
                flight(source, k, history_id);
            }
            D.EndDeferredFlightStats();
        }
        if (K_T && T.RecombinSourceSum() > 0.)
        {
            T.BeginDeferredFlightStats(T.NumPar_Grid());
            for (int k = 1; k <= numPar_flight; k++)
            {
                const std::uint64_t history_id =
                    startHistoryRandomStream(
                        &T, SourceStratum::Recombination, k,
                        HistoryPhase::Other);
                const int source = T.sampleRecombinCell();
                P = &T;
                P->Init(4, source);
                flight(source, k, history_id);
            }
            T.EndDeferredFlightStats();
        }
    }
    if (K_Pump)
    {
        if (K_D && Num_D2_pump > 0. && numPar_flight_D2 > 0)
        {
            D2.BeginDeferredFlightStats(Num_D2_pump / (double)numPar_flight_D2);
            for (int i = 0; i < numPar_flight_D2; i++)
            {
                const std::uint64_t history_id =
                    startHistoryRandomStream(
                        &D2, SourceStratum::Puff,
                        static_cast<std::uint64_t>(i + 1),
                        HistoryPhase::Other);
                P = &D2;
                P->Init(8, 0);
                flight(i, 0, history_id);
                if (StepLog)
                    cout << "Puff " << i << " finished;" << endl;
            }
            D2.EndDeferredFlightStats();
        }
        if (K_T && Num_T2_pump > 0. && numPar_flight_T2 > 0)
        {
            T2.BeginDeferredFlightStats(Num_T2_pump / (double)numPar_flight_T2);
            for (int i = 0; i < numPar_flight_T2; i++)
            {
                const std::uint64_t history_id =
                    startHistoryRandomStream(
                        &T2, SourceStratum::Puff,
                        static_cast<std::uint64_t>(i + 1),
                        HistoryPhase::Other);
                P = &T2;
                P->Init(8, 0);
                flight(i, 0, history_id);
                if (StepLog)
                    cout << "Puff " << i << " finished;" << endl;
            }
            T2.EndDeferredFlightStats();
        }
    }
    if (K_Methane && Num_CD4_pump > 0. && numPar_flight_CD4 > 0)
    {
        CD4.BeginDeferredFlightStats(Num_CD4_pump / (double)numPar_flight_CD4);
        for (int i = 0; i < numPar_flight_CD4; i++)
        {
            /*if (i % 1000 == 0 && i != numPar_flight_CD4)
            {
                D.Stat(2);
                D2.Stat(2);
                CD4.Stat(2);
                CD3.Stat(2);
                CD2.Stat(2);
                CD1.Stat(2);
                C.Stat(2);
                Ar.Stat(2);
                Output();
            }*/
            const std::uint64_t history_id =
                startHistoryRandomStream(
                    &CD4, SourceStratum::Methane,
                    static_cast<std::uint64_t>(i + 1),
                    HistoryPhase::Other);
            P = &CD4;
            P->Init(5, 0);
            flight(i, 0, history_id);
            if (StepLog)
                cout << "CD4 Puff " << i << " finished;" << endl;
        }
        CD4.EndDeferredFlightStats();
    }
    if (K_Ar && Num_CD4_pump > 0. && numPar_flight_CD4 > 0)
    {
        Ar.BeginDeferredFlightStats(Num_CD4_pump / (double)numPar_flight_CD4);
        for (int i = 0; i < numPar_flight_CD4; i++)
        {
            /*if (i % 1000 == 0 && i != numPar_flight_CD4)
            {
                D.Stat(2);
                D2.Stat(2);
                CD4.Stat(2);
                CD3.Stat(2);
                CD2.Stat(2);
                CD1.Stat(2);
                C.Stat(2);
                Ar.Stat(2);
                Output();
            }*/
            const std::uint64_t history_id =
                startHistoryRandomStream(
                    &Ar, SourceStratum::Argon,
                    static_cast<std::uint64_t>(i + 1),
                    HistoryPhase::Other);
            P = &Ar;
            P->Init(5, 0);
            flight(i, 0, history_id);
            if (StepLog)
                cout << "Ar Puff " << i << " finished;" << endl;
        }
        Ar.EndDeferredFlightStats();
    }
    if (K_C && Num_CD4_pump > 0. && numPar_flight_CD4 > 0)
    {
        C.BeginDeferredFlightStats(Num_CD4_pump / (double)numPar_flight_CD4);
        D.BeginDeferredFlightStats(4. * Num_CD4_pump / (double)numPar_flight_CD4);
        for (int i = 0; i < numPar_flight_CD4; i++)
        {
            /*if (i % 1000 == 0 && i != numPar_flight_CD4)
            {
                D.Stat(2);
                D2.Stat(2);
                CD4.Stat(2);
                CD3.Stat(2);
                CD2.Stat(2);
                CD1.Stat(2);
                C.Stat(2);
                Ar.Stat(2);
                Output();
            }*/
            const std::uint64_t carbon_history_id =
                startHistoryRandomStream(
                    &C, SourceStratum::Carbon,
                    static_cast<std::uint64_t>(i + 1),
                    HistoryPhase::Other);
            P = &C;
            P->Init(5, 0);
            flight(i, 0, carbon_history_id);
            if (StepLog)
                cout << "C Puff " << i << " finished;" << endl;
            const std::uint64_t deuterium_history_id =
                startHistoryRandomStream(
                    &D, SourceStratum::Carbon,
                    static_cast<std::uint64_t>(i + 1),
                    HistoryPhase::Other);
            P = &D;
            P->Init(5, 0);
            flight(i, 0, deuterium_history_id);
            if (StepLog)
                cout << "D2 Puff " << i << " finished;" << endl;
        }
        C.EndDeferredFlightStats();
        D.EndDeferredFlightStats();
    }
    if (OutputMode == "wall_only")
    {
        FinalizeConservationTallies();
    }
    else
    {
        if (K_H)
        {
            H.Stat(2);
            H2.Stat(2);
            H.Stat_Tri(2);
            H2.Stat_Tri(2);
        }
        if (K_D)
        {
            D.Stat(2);
            D2.Stat(2);
            D.Stat_Tri(2);
            D2.Stat_Tri(2);
        }
        if (K_T)
        {
            T.Stat(2);
            T2.Stat(2);
            T.Stat_Tri(2);
            T2.Stat_Tri(2);
        }
        if (K_Methane)
        {
            CD4.Stat(2);
            CD3.Stat(2);
            CD2.Stat(2);
            CD1.Stat(2);
            C.Stat(2);
        }
        if (K_C)
            Ar.Stat(2);
    }
}

void flight(int i, int j, std::uint64_t history_id)
{
    Particle *const primary_particle = P;
    const bool track_d_wall_history =
        primary_particle == &D || primary_particle == &D2;
    const bool track_cx_history = WallH5Level >= 2;
    if (history_id == 0)
        throw std::logic_error(
            "flight requires a pre-seeded nonzero history_id");
    bool cx_history_started = false;
    bool wall_history_started = false;
    try
    {
        if (track_cx_history)
        {
            D.BeginCxHistory(
                history_id, primary_particle->primarySourceStratum(),
                particleSpeciesCode(primary_particle));
            cx_history_started = true;
        }
        if (track_d_wall_history)
        {
            primary_particle->BeginPrimaryHistory(history_id);
            const int primary_species = primary_particle == &D ? 3 : 4;
            D_W_sputtered.beginHistory(
                history_id,
                static_cast<int>(
                    primary_particle->primarySourceStratum()),
                primary_species);
            wall_history_started = true;
        }
    }
    catch (...)
    {
        if (cx_history_started)
            D.EndCxHistory();
        throw;
    }

    // out.open("test.txt");
    if (NumPar_now <= 1.)
        P->SetWeight(0.);
    Num_Reflect = 0;
    Num_Reflect_Core = 0;
    if (K_log)
    {
        name_Xlog = "Outputfile/test/log/" + P->name() + "_1_Xlog";
        name_Xlog += "_" + to_string(i) + "_" + to_string(j) + ".txt";
        name_Vlog = "Outputfile/test/log/" + P->name() + "_1_Vlog";
        name_Vlog += "_" + to_string(i) + "_" + to_string(j) + ".txt";
        Xlog.open(name_Xlog);
        Vlog.open(name_Vlog);
    }
    // step_now = 0;
    try
    {
        if (MeshMode == 1)
            Push(P);
        else if (MeshMode == 3)
            Push_Tri(P);
    }
    catch (...)
    {
        if (wall_history_started)
            D_W_sputtered.endHistory();
        if (cx_history_started)
        {
            try
            {
                D.EndCxHistory();
            }
            catch (...)
            {
            }
        }
        throw;
    }
    if (wall_history_started)
        D_W_sputtered.endHistory();
    if (cx_history_started)
        D.EndCxHistory();
    // PartoPar_Temp.ParChange();
    //  out.close();
    if (K_log)
    {
        Xlog.close();
        Vlog.close();
        if (P != &C)
        {
            // remove(name_Xlog.c_str());
            // remove(name_Vlog.c_str());
        }
    }
}
