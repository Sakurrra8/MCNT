#include "Particle.h"
#include <chrono>
#include <filesystem>
#include <limits>

// An initial-flight diagnostic: use the production tracer and collision kernel,
// but stop before a surface response or any post-collision flight.
void Particle::WriteInitialDFlightEvent(std::ostream &out, std::ostream *cx_probe,
                                       std::ostream *cx_pair, int replicates)
{
    if (this != &D || Charge_ != 0 || has_last_cx_ ||
        MeshMode != 3 || K_flight != 1 || K_NNCs || K_CX_DT ||
        K_Roulette || K_Splitting || K_EireneWallSide == 2)
        throw std::logic_error("Unsupported initial D flight diagnostic state");
    const auto core_before = core_loss_events_;
    const auto open_before = additional_cell_open_escape_events_;
    const double missing = std::numeric_limits<double>::quiet_NaN();
    P = this;
    track();
    std::string outcome = "numerical_loss";
    double post_energy = missing;
    std::array<double, 3> post_velocity{{missing, missing, missing}};
    double nu_cx = missing, nu_ion = missing;
    double local_ti = missing, local_te = missing, local_ne = missing, local_ni = missing;
    const double pre_energy = 0.5 * mass_ *
        (Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2])) / qe;
    int surface_type = -1, surface_index = -1;
    double event_r = X_[0], event_z = X_[1];
    const int tri = Tri_Index_, b2_i = XY_[0], b2_j = XY_[1];
    if (IfColl_ && Weight_ > 0.)
    {
        if (b2_i < 0 || b2_i >= N_poloidal || b2_j < 0 || b2_j >= N_radial)
            throw std::runtime_error("Initial volume event has no plasma cell");
        local_ti = Ti[b2_i][b2_j];
        local_te = Te[b2_i][b2_j];
        local_ne = ne[b2_i][b2_j];
        local_ni = n_D_1[b2_i][b2_j];
        nu_cx = CX_[0].cs_now();
        nu_ion = Ion_[0].cs(tri);
        const std::array<double, 3> incoming{{V_[0], V_[1], V_[2]}};
        Coll();
        if (has_last_cx_ && cx_count_ == 1 && Weight_ > 0.)
        {
            outcome = "CX";
            post_energy = 1.5 * Tn_;
            for (int component = 0; component < 3; ++component)
                post_velocity[component] = V_[component];
            if (cx_probe) WriteCxFirstFateProbe(*cx_probe, incoming);
            if (cx_pair) WriteCxPairedProbe(*cx_pair, incoming, replicates);
        }
        else if (Weight_ == 0. && fate_[1] == 5)
            outcome = "ionization";
        else
        {
            std::ostringstream detail;
            detail << "Initial D collision is neither CX nor ionization: history="
                   << primary_history_id_ << " source=" << static_cast<int>(primary_source_stratum_)
                   << " weight=" << Weight_ << " fate=" << fate_[0] << ',' << fate_[1]
                   << " cx_count=" << cx_count_ << " has_cx=" << has_last_cx_
                   << " cell=" << b2_i << ',' << b2_j << " zone=" << Zone_
                   << " rates=" << nu_cx << ',' << nu_ion
                   << " factors=" << CX_factor << ',' << Ion_factor << ','
                   << R_with_H_factor << ',' << R_with_H2_factor;
            throw std::runtime_error(detail.str());
        }
    }
    else if (core_loss_events_ > core_before || Zone_ == 1)
        outcome = "core_escape";
    else if (additional_cell_open_escape_events_ > open_before)
        outcome = "open_escape";
    else if (Weight_ > 0. && Zone_ == 7)
    {
        surface_type = static_cast<int>(InterscePoint[0][4]);
        surface_index = static_cast<int>(InterscePoint[0][3]);
        event_r = InterscePoint[0][1];
        event_z = InterscePoint[0][2];
        if (surface_type == 11)
            outcome = "physical_wall";
        else if (surface_type == 1)
            outcome = "target";
    }
    out << outcome << ',' << event_r << ',' << event_z << ',' << tri << ','
        << b2_i << ',' << b2_j << ',' << local_ti << ',' << local_te << ','
        << local_ne << ',' << local_ni << ',' << nu_cx << ',' << nu_ion << ','
        << pre_energy << ',' << post_energy << ',' << post_velocity[0] << ','
        << post_velocity[1] << ',' << post_velocity[2] << ','
        << surface_type << ',' << surface_index << '\n';
}

void Particle::WriteCxFirstFateProbe(std::ostream &out,
                                    const std::array<double, 3> &incoming)
{
    if (this != &D || !has_last_cx_ || cx_count_ != 1 || Charge_ != 0 ||
        MeshMode != 3 || K_flight != 1 || K_Tn != 1 || K_database != 2 ||
        K_Vi != 1 || K_Maxwell != 1 || K_NNCs || K_CX_DT || K_Roulette ||
        K_Splitting || K_EireneWallSide == 2 || cx_flight_probe_)
        throw std::logic_error("Unsupported CX first-fate probe state");
    const State birth = SaveState();
    CalLambda();
    CxFlightProbe probe;
    probe.birth_cx = CX_[0].cs_now();
    probe.birth_ion = Ion_[0].cs_now();
    const int i = XY_[0], j = XY_[1];
    out << primary_history_id_ << ',' << sourceStratumName(primary_source_stratum_)
        << ',' << diagnosticEventWeight() << ',' << 1.5 * Tn_ << ',' << X_[0] << ',' << X_[1]
        << ',' << Tri_Index_ << ',' << i << ',' << j << ',' << Ti[i][j]
        << ',' << Te[i][j] << ',' << n_D_1[i][j] << ',' << ne[i][j];
    for (double value : incoming) out << ',' << value;
    for (int c = 0; c < 3; ++c) out << ',' << V_[c];
    for (int c = 0; c < 3; ++c) out << ',' << ua_D_1[i][j] * B[i][j][c];
    out << ',' << probe.birth_cx << ',' << probe.birth_ion;

    const auto boundary = [this](unsigned long long core_before,
                                 unsigned long long open_before)
    {
        if (core_loss_events_ > core_before || Zone_ == 1)
            return std::string("core_escape");
        if (additional_cell_open_escape_events_ > open_before)
            return std::string("open_escape");
        if (Weight_ > 0. && Zone_ == 7)
        {
            if (InterscePoint[0][4] == 11) return std::string("physical_wall");
            if (InterscePoint[0][4] == 1) return std::string("target");
        }
        return std::string("numerical_loss");
    };
    try
    {
        auto core_before = core_loss_events_;
        auto open_before = additional_cell_open_escape_events_;
        track();
        std::string history;
        if (IfColl_ && Weight_ > 0.)
        {
            Coll();
            if (cx_count_ == 2 && Weight_ > 0.) history = "CX";
            else if (Weight_ == 0. && fate_[1] == 5) history = "ionization";
            else throw std::runtime_error("Unexpected probe collision channel");
        }
        else history = boundary(core_before, open_before);

        RestoreState(birth);
        core_before = core_loss_events_;
        open_before = additional_cell_open_escape_events_;
        // Follow the complete collision-free continuation, including transparent
        // exits/re-entry. Its process-local tallies are not production outputs.
        cx_flight_probe_ = &probe;
        track();
        cx_flight_probe_ = nullptr;
        if (IfColl_) throw std::runtime_error("Collision in shadow flight");
        const std::string end = boundary(core_before, open_before);
        out << ',' << history << ',' << end;
        for (const auto &p : {probe.local, probe.path})
            out << ',' << p.cx << ',' << p.ion << ',' << p.survival;
        out << ',' << probe.plasma_seconds << ',' << probe.path.tau_cx
            << ',' << probe.path.tau_ion << '\n';
        RestoreState(birth);
    }
    catch (...)
    {
        cx_flight_probe_ = nullptr;
        RestoreState(birth);
        throw;
    }
}

int RunDSourceFirstEvents(int argc, char *argv[])
{
    namespace fs = std::filesystem;
    const bool cx_probe = argc >= 2 && std::string(argv[1]) == "--source-cx-probe";
    const bool cx_pair = argc >= 2 && std::string(argv[1]) == "--source-cx-paired";
    if (argc != (cx_pair ? 7 : 5))
        throw std::invalid_argument(
            "Usage: mcnt --source-first-event|--source-cx-probe SETTINGS NEW_OUT N; --source-cx-paired SETTINGS NEW_OUT N REPLICATES SEED");
    std::size_t consumed = 0;
    const std::string count_text(argv[4]);
    const auto count = std::stoll(count_text, &consumed);
    if (consumed != count_text.size() || count < 2 || count > 10000000)
        throw std::invalid_argument("Samples per source must be in [2, 10000000]");
    if (!fs::is_regular_file(argv[2]))
        throw std::invalid_argument("Settings file does not exist");
    const auto destination = fs::absolute(argv[3]);
    if (fs::exists(destination))
        throw std::invalid_argument("First-event output directory must not already exist");
    std::string output = destination.string() + "/";
    char *init_args[] = {argv[0], argv[2], output.data()};
    const auto start = std::chrono::steady_clock::now();
    Initialize(3, init_args);
    int replicates = 1;
    if (cx_pair)
    {
        consumed = 0;
        const std::string rep_text(argv[5]), seed_text(argv[6]);
        replicates = std::stoi(rep_text,&consumed);
        if (consumed != rep_text.size() || replicates < 1 || replicates > 64)
            throw std::invalid_argument("Paired replicates must be in [1,64]");
        consumed = 0;
        RandomSeed = std::stoull(seed_text,&consumed);
        if (consumed != seed_text.size() || seed_text.empty() || seed_text[0] == '-')
            throw std::invalid_argument("Invalid paired master seed");
        if (DCxProductSampling != 0 || !K_WSputterDiagnostics)
            throw std::invalid_argument("Paired mode needs baseline source cohort and W yield diagnostics");
    }
    if (!K_D || MeshMode != 3 || K_flight != 1 || K_Tn != 1 ||
        K_NNCs || K_CX_DT || K_Roulette || K_Splitting ||
        HistoryThreads != 1 || K_EireneWallSide == 2)
        throw std::invalid_argument("First-event mode requires serial analog mesh3 D, no n-n/cross-isotope CX/VR/backside transmission");
    if ((cx_probe || cx_pair) && (K_database != 2 || K_Vi != 1 || K_Maxwell != 1 ||
                     EireneHeavyEnergyScale != 1.))
        throw std::invalid_argument("CX probe requires EIRENE rates, K_Vi=1 and Maxwell sampling");
    OutputMode = "diagnostic";
    K_BenchmarkCore = false;
    WallH5Level = 1;
    if (!fs::create_directories(destination))
        throw std::runtime_error("Cannot create first-event destination");
    fs::copy_file(argv[2], destination / "source_settings.snapshot.log");
    std::ofstream manifest(Outputpath + "source_first_event_manifest.txt");
    if (!manifest)
        throw std::runtime_error("Cannot write first-event manifest");
    manifest << "mode=" << (cx_pair ? "cx_sampling_pair" : cx_probe ? "source_cx_probe" : "source_first_event")
             << "\ncode_version=" << CodeVersion
             << "\ncase_path=" << fs::absolute(Casepath).string()
             << "\nsamples_per_active_D_source=" << count
             << "\nrandom_seed=" << RandomSeed
             << "\nhistory_rng_phase=5\ntransport_executed="
             << ((cx_pair || cx_probe) ? "initial_flight_and_first_CX_continuation" : "initial_flight_only")
             << "\nsource_scope=initial_D_target_and_radial_interface"
             << "\nexcluded=D2_descendants_volume_sources_surface_reemission"
             << ((cx_pair || cx_probe) ? "_post_first_fate_flight" : "_post_CX_flight")
             << "\nstop=first_CX_or_ionization_or_material_hit_or_escape"
             << "\ndiagnostic_overrides=OutputMode:diagnostic,WallH5Level:1"
             << "\nenergy_unit=eV_per_D_atom\nhigh_energy_cut_eV=" << MCHighEnergyThresholdEV << '\n'
             << "D_CX_product_sampling=" << DCxProductSampling << '\n';
    manifest.flush();
    if (cx_pair)
        manifest << "paired_scope=first_CX_of_initial_D_then_one_post_CX_flight\n"
                 << "paired_modes=0:legacy_Maxwell,1:sigma_g_rejection\n"
                 << "paired_replicates=" << replicates << '\n'
                 << "paired_proposal_stream=700000+replicate\n"
                 << "paired_transport_stream=800000+replicate\n"
                 << "paired_W=direct_physical_wall_yield_only_not_eventual_erosion\n"
                 << "paired_weight=primary_represented_rate/replicates\n";
    if (cx_probe || cx_pair)
        manifest << "cx_probe_scope=first_CX_of_initial_D_sources_only\n"
                 << "cx_probe_denominator=all_first_CX_births_in_selected_energy_bin\n"
                 << "cx_probe_L=birth_rates_on_same_plasma_support\n"
                 << "cx_probe_P=cell_rates_along_complete_collision_free_production_path\n"
                 << "cx_probe_H=analog_first_event_from_identical_birth_state\n"
                 << "cx_probe_unresolved=survival_assigned_to_numerical_loss\n"
                 << "cx_probe_tallies=isolated_diagnostic_only_not_production_HDF5\n"
                 << "cx_product_sampler=unchanged_unweighted_drifting_Maxwell\n";
    Tools::SeedGlobal(RandomSeed);
    Read();
    Prepare();
    const auto prepared = std::chrono::steady_clock::now();
    if (cx_probe)
    {
        EIRENE sigma(1, 2107, "hydhel");
        if (std::abs(sigma.data(0) + 32.74123792568) > 1.e-10 ||
            sigma.data(15) != .1 || sigma.data(16) != 5.e5)
            throw std::runtime_error("HYDHEL H.1 3.1.8 table location/units changed");
        std::ofstream coefficients(Outputpath + "cx_h1_coefficients.csv");
        std::ofstream cross_section(Outputpath + "cx_h1_cross_section.csv");
        coefficients << "index,value\n" << std::setprecision(17);
        for (int i = 0; i < 17; ++i) coefficients << i << ',' << sigma.data(i) << '\n';
        cross_section << "E_H_lab_eV,sigma_m2\n" << std::setprecision(17);
        for (int i = 0; i <= 120; ++i)
        {
            const double energy = std::pow(10., -4. + i / 10.);
            cross_section << energy << ',' << sigma.cal(0., energy) << '\n';
        }
        coefficients.close(); cross_section.close();
        if (!coefficients || !cross_section)
            throw std::runtime_error("Failed exporting CX H.1 kernel");
    }
    SampleDSourceFirstEvents(static_cast<int>(count), cx_probe, cx_pair, replicates);
    const auto done = std::chrono::steady_clock::now();
    manifest << "prepare_seconds=" << std::chrono::duration<double>(prepared - start).count()
             << "\ntrace_and_output_seconds=" << std::chrono::duration<double>(done - prepared).count()
             << "\nstatus=complete\n";
    manifest.close();
    if (!manifest)
        throw std::runtime_error("Failed writing first-event manifest");
    std::cout << "Source first-event complete: " << Outputpath << '\n';
    return 0;
}
