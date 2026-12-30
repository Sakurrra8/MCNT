#include "Global.h"
#include "Particle.h"

#include <chrono>
#include <filesystem>

namespace
{
using Clock = std::chrono::steady_clock;

double elapsedSeconds(const Clock::time_point &start, const Clock::time_point &end)
{
	return std::chrono::duration<double>(end - start).count();
}

void printRuntimeReport(const std::vector<std::pair<std::string, double>> &stages, double total_seconds)
{
	std::cout << std::endl;
	std::cout << "===== Runtime report =====" << std::endl;
	for (const auto &stage : stages)
	{
		std::cout << std::left << std::setw(12) << stage.first << std::right << std::fixed << std::setprecision(3)
		          << stage.second << " s" << std::endl;
	}
	std::cout << std::left << std::setw(12) << "Total" << std::right << std::fixed << std::setprecision(3)
	          << total_seconds << " s" << std::endl;
	std::cout << "==========================" << std::endl;

	if (!Outputpath.empty())
	{
		std::ofstream out(Outputpath + "runtime_report.txt");
		if (out.is_open())
		{
			out << "Stage Seconds" << std::endl;
			for (const auto &stage : stages)
			{
				out << stage.first << " " << std::fixed << std::setprecision(6) << stage.second << std::endl;
			}
			out << "Total " << std::fixed << std::setprecision(6) << total_seconds << std::endl;
		}
	}
}

void printVarianceReductionReport()
{
	std::cout << std::endl;
	std::cout << "===== Variance reduction report =====" << std::endl;
	std::cout << "Russian roulette: " << (K_Roulette ? "on" : "off")
			  << ", trials=" << RouletteTrials << ", survived=" << RouletteSurvived
			  << ", killed=" << RouletteKilled << std::endl;
	std::cout << "Regional importance sampling: " << (K_Splitting ? "on" : "off")
			  << ", events=" << SplitEvents << ", children=" << SplitChildrenCreated
			  << ", max_pending=" << SplitMaxPendingStates << std::endl;
	std::cout << "Importance regions: outside=" << RegionImportance[0]
			  << ", divertor=" << RegionImportance[1]
			  << ", main_chamber=" << RegionImportance[2]
			  << ", main_poloidal=[" << ImportanceMainPoloidalBegin
			  << ',' << ImportanceMainPoloidalEnd << ']' << std::endl;
	std::cout << "Importance roulette: trials=" << ImportanceRouletteTrials
			  << ", survived=" << ImportanceRouletteSurvived
			  << ", killed=" << ImportanceRouletteKilled
			  << ", split_suppressed_min=" << SplitSuppressedByMinWeight << std::endl;
	std::cout << "=====================================" << std::endl;

	if (!Outputpath.empty())
	{
		std::ofstream out(Outputpath + "variance_reduction_report.txt");
		if (out.is_open())
		{
			out << "Parameter Value\n"
				<< "K_Roulette " << K_Roulette << '\n'
				<< "K_Splitting " << K_Splitting << '\n'
				<< "W_RouletteMin " << W_RouletteMin << '\n'
				<< "W_RouletteTarget " << W_RouletteTarget << '\n'
				<< "W_SplitMax " << W_SplitMax << '\n'
				<< "W_SplitTarget " << W_SplitTarget << '\n'
				<< "W_SplitMin " << W_SplitMin << '\n'
				<< "MaxSplit " << MaxSplit << '\n'
				<< "MaxSplitDepth " << MaxSplitDepth << '\n'
				<< "ImportanceOutside " << RegionImportance[0] << '\n'
				<< "ImportanceDivertor " << RegionImportance[1] << '\n'
				<< "ImportanceMainChamber " << RegionImportance[2] << '\n'
				<< "ImportanceMainPoloidalBegin " << ImportanceMainPoloidalBegin << '\n'
				<< "ImportanceMainPoloidalEnd " << ImportanceMainPoloidalEnd << '\n'
				<< "RouletteTrials " << RouletteTrials << '\n'
				<< "RouletteSurvived " << RouletteSurvived << '\n'
				<< "RouletteKilled " << RouletteKilled << '\n'
				<< "SplitEvents " << SplitEvents << '\n'
				<< "SplitChildrenCreated " << SplitChildrenCreated << '\n'
				<< "SplitMaxPendingStates " << SplitMaxPendingStates << '\n'
				<< "SplitSuppressedByMinWeight " << SplitSuppressedByMinWeight << '\n'
				<< "ImportanceRouletteTrials " << ImportanceRouletteTrials << '\n'
				<< "ImportanceRouletteSurvived " << ImportanceRouletteSurvived << '\n'
				<< "ImportanceRouletteKilled " << ImportanceRouletteKilled << '\n';
		}
	}
}
}

int runTargetSourceOnly(int argc, char *argv[])
{
    if (argc != 5)
        throw std::invalid_argument(
            "Usage: mcnt --target-source-only SETTINGS NEW_OUTPUT_DIRECTORY SAMPLES_PER_STRATUM");
    const std::string count_text(argv[4]);
    std::size_t consumed = 0;
    const long long count = std::stoll(count_text, &consumed);
    if (consumed != count_text.size() || count < 2 || count > 100000000)
        throw std::invalid_argument("Samples per stratum must be in [2, 100000000]");
    if (!std::filesystem::is_regular_file(argv[2]))
        throw std::invalid_argument("Target source settings file does not exist");
    const auto destination = std::filesystem::absolute(argv[3]);
    if (std::filesystem::exists(destination))
        throw std::invalid_argument("Source-only output directory must not already exist");
    std::string output_directory = destination.string() + "/";
    char *init_args[] = {argv[0], argv[2], output_directory.data()};
    std::vector<std::pair<std::string, double>> stages;
    const auto start = Clock::now();
    auto previous = start;
    const auto stage = [&](const std::string &name)
    {
        const auto now = Clock::now();
        stages.push_back({name, elapsedSeconds(previous, now)});
        previous = now;
    };
    Initialize(3, init_args);
    if (!K_D || !K_Recyc || MeshMode != 3 || HistoryThreads != 1)
        throw std::invalid_argument("Source-only requires serial MeshMode=3 D target recycling");
    // Only diagnostics are overridden; all source-physics settings remain intact.
    OutputMode = "diagnostic";
    K_BenchmarkCore = false;
    if (!std::filesystem::create_directories(destination))
        throw std::runtime_error("Cannot create fresh source-only output directory");
    std::filesystem::copy_file(argv[2], destination / "source_settings.snapshot.log");
    std::ofstream manifest(Outputpath + "target_source_only_manifest.txt");
    if (!manifest)
        throw std::runtime_error("Cannot write source-only manifest");
    manifest << "mode=target_source_only\ntransport_executed=0\n"
             << "sampling=new_independent_source_model_resampling\n"
             << "code_version=" << CodeVersion << '\n'
             << "settings_path=" << std::filesystem::absolute(argv[2]).string() << '\n'
             << "case_path=" << std::filesystem::absolute(Casepath).string() << '\n'
             << "samples_per_active_species_side=" << count << '\n'
             << "random_seed=" << RandomSeed << '\n'
             << "history_rng_phase=4\noutput_mode_override=diagnostic\n"
             << "source_scope=initial_target_D_and_D2_only\n"
             << "excluded_sources=secondary_reemission_boundary_volume_puff\n"
             << "energy_unit=eV_per_particle\nhigh_energy_cut_eV=" << MCHighEnergyThresholdEV << '\n';
    manifest.flush();
    Tools::SeedGlobal(RandomSeed);
    stage("Initialize");
    Read();
    stage("Read");
    Prepare();
    stage("Prepare");
    SampleDTargetSourcesOnly(static_cast<int>(count));
    stage("SourceSampling");
    TargetSourceDiagnosticsOutput();
    stage("OutputIO");
    printRuntimeReport(stages, elapsedSeconds(start, Clock::now()));
    manifest << "status=complete\n";
    manifest.close();
    if (!manifest)
        throw std::runtime_error("Failed writing source-only manifest");
    std::cout << "Target source-only diagnostics complete: " << Outputpath << '\n';
    return 0;
}

int main(int argc, char *argv[])

{
	if (argc == 2 && std::string(argv[1]) == "--version")
	{
		std::cout << CodeVersion << '\n';
		return 0;
	}
	if (argc >= 2 && std::string(argv[1]) == "--target-source-only")
	{
		try
		{
			return runTargetSourceOnly(argc, argv);
		}
		catch (const std::exception &error)
		{
			std::cerr << "Target source-only failed: " << error.what() << '\n';
			return 1;
		}
	}
	if (argc >= 2 && (std::string(argv[1]) == "--source-first-event" ||
	                  std::string(argv[1]) == "--source-cx-probe" ||
	                  std::string(argv[1]) == "--source-cx-paired"))
	{
		try { return RunDSourceFirstEvents(argc, argv); }
		catch (const std::exception &error)
		{
			std::cerr << "Source first-event failed: " << error.what() << '\n';
			return 1;
		}
	}
	if (argc == 2 &&
		std::string(argv[1]) == "--self-test-last-cx-lineage")
	{
		const bool passed = Particle::RunLastCxLineageRegression();
		std::cout << "last-CX lineage regression "
				  << (passed ? "passed" : "failed") << '\n';
		return passed ? 0 : 1;
	}
	std::vector<std::pair<std::string, double>> runtime_stages;
	auto total_start = Clock::now();
	auto stage_start = total_start;

	Initialize(argc, argv);
	Tools::SeedGlobal(RandomSeed);
	auto stage_end = Clock::now();
	runtime_stages.push_back({"Initialize", elapsedSeconds(stage_start, stage_end)});
	stage_start = stage_end;

	Read();
	stage_end = Clock::now();
	runtime_stages.push_back({"Read", elapsedSeconds(stage_start, stage_end)});
	stage_start = stage_end;

	Prepare();
	stage_end = Clock::now();
	runtime_stages.push_back({"Prepare", elapsedSeconds(stage_start, stage_end)});
	stage_start = stage_end;

	Moncar();
	stage_end = Clock::now();
	runtime_stages.push_back({"Transport", elapsedSeconds(stage_start, stage_end)});
	stage_start = stage_end;

	Output();
	stage_end = Clock::now();
	runtime_stages.push_back({"OutputIO", elapsedSeconds(stage_start, stage_end)});

	printRuntimeReport(runtime_stages, elapsedSeconds(total_start, stage_end));
	printVarianceReductionReport();
	return 0;
}
