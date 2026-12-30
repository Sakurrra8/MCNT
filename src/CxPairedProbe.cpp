#include "Particle.h"
#include <limits>

void Particle::WriteCxPairedProbe(std::ostream &out,
                                  const std::array<double,3> &incoming, int replicates)
{
    if (this != &D || Charge_ != 0 || !has_last_cx_ || cx_count_ != 1 ||
        DCxProductSampling != 0 || !K_WSputterDiagnostics || replicates < 1)
        throw std::logic_error("Paired CX probe needs the initial-D first-CX cohort");
    const State birth = SaveState();
    const double primary_weight = diagnosticEventWeight();
    const int bi = XY_[0], bj = XY_[1];
    const double missing = std::numeric_limits<double>::quiet_NaN();
    try
    {
        for (int rep = 0; rep < replicates; ++rep)
        {
            for (int mode = 0; mode < 2; ++mode)
            {
                RestoreState(birth);
                for (int c = 0; c < 3; ++c) V_[c] = incoming[c];
                // Shared proposal stream; transport is re-seeded separately so
                // rejection counts cannot shift the flight/collision variates.
                Tools::SeedHistory(RandomSeed,700000+rep,primary_history_id_);
                const auto proposals = SampleDCxIonVelocity(mode == 1);
                for (int c = 0; c < 3; ++c) V_[c] = V_D_1_now[c];
                Tn_ = mass_/(3.*qe) * (Tools::sqr(V_[0])+Tools::sqr(V_[1])+Tools::sqr(V_[2]));
                const double birth_energy = 1.5*Tn_;
                const auto birth_velocity = V_;
                last_cx_energy_after_eV_ = birth_energy;
                Tools::SeedHistory(RandomSeed,800000+rep,primary_history_id_);
                const auto core_before = core_loss_events_;
                const auto open_before = additional_cell_open_escape_events_;
                track();
                std::string fate = "numerical_loss";
                double theta = missing, yield = 0.;
                int surface_type = -1, surface_index = -1;
                const double event_r = X_[0], event_z = X_[1];
                if (IfColl_ && Weight_ > 0.)
                {
                    Coll();
                    if (cx_count_ == 2 && Weight_ > 0.) fate = "CX";
                    else if (Weight_ == 0. && fate_[1] == 5) fate = "ionization";
                    else throw std::runtime_error("Unexpected paired first-collision channel");
                }
                else if (core_loss_events_ > core_before || Zone_ == 1)
                    fate = "core_escape";
                else if (additional_cell_open_escape_events_ > open_before)
                    fate = "open_escape";
                else if (Weight_ > 0. && Zone_ == 7)
                {
                    surface_type = static_cast<int>(InterscePoint[0][4]);
                    surface_index = static_cast<int>(InterscePoint[0][3]);
                    if (surface_type == 11 || surface_type == 1)
                    {
                        fate = surface_type == 11 ? "physical_wall" : "target";
                        theta = CalAngle(surface_index);
                        if (surface_type == 11)
                            yield = D_W_sputtered.yieldAt(birth_energy,theta);
                    }
                }
                out << primary_history_id_ << ',' << sourceStratumName(birth.primarySourceStratum)
                    << ',' << rep << ',' << mode << ',' << primary_weight/replicates
                    << ',' << primary_weight << ',' << birth.X[0] << ',' << birth.X[1]
                    << ',' << birth.Tri_Index << ',' << bi << ',' << bj << ',' << Ti[bi][bj]
                    << ',' << Te[bi][bj] << ',' << n_D_1[bi][bj] << ',' << ne[bi][bj];
                for (double v : incoming) out << ',' << v;
                for (int c = 0; c < 3; ++c) out << ',' << birth_velocity[c];
                out << ',' << birth_energy << ',' << proposals << ',' << fate
                    << ',' << event_r << ',' << event_z << ',' << surface_type
                    << ',' << surface_index << ',' << theta << ',' << yield << '\n';
            }
        }
        RestoreState(birth);
    }
    catch (...)
    {
        RestoreState(birth);
        throw;
    }
}
