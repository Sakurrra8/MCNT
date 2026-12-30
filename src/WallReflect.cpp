#include "Particle.h"
#include <iomanip>
#include <array>
#include <cmath>

namespace
{
void accumulateDWallOrTargetImpact()
{
    const int surface_type = static_cast<int>(InterscePoint[0][4]);
    const int surface_index = static_cast<int>(InterscePoint[0][3]);
    int stats_index = -1;
    double x1 = 0.;
    double y1 = 0.;
    double x2 = 0.;
    double y2 = 0.;

    if (surface_type == 11)
    {
        stats_index = surface_index;
        x1 = Grid1.Wall(surface_index, 0);
        y1 = Grid1.Wall(surface_index, 1);
        x2 = Grid1.Wall(surface_index + 1, 0);
        y2 = Grid1.Wall(surface_index + 1, 1);
    }
    else if (surface_type == 1 && MeshMode == 3)
    {
        stats_index = Grid1.Wall_num() + surface_index;
        x1 = Grid4.Target(surface_index, 0);
        y1 = Grid4.Target(surface_index, 1);
        x2 = Grid4.Target(surface_index, 2);
        y2 = Grid4.Target(surface_index, 3);
    }
    else
    {
        return;
    }

    const double energy_eV = 1.5 * D.Tn();
    const double mu =
        cosIncidence3D(x1, y1, x2, y2, D.V(0), D.V(1), D.V(2));
    D_W_sputtered.accumulate(D.MakeWallImpactEvent(
        stats_index, surface_type, surface_index,
        energy_eV, mu, D.DiagnosticWeight()));
}

// Wide grid: neutrals incident on each target face (EIRENE fort.44 wldna / ewlda / wldnm)
struct WideIncidentTally
{
    double d_weight = 0., d_energy = 0., d_reflection = 0., d2_weight = 0.;
};
// D atoms on each face, by origin: 0 no CX yet (source/reflected/dissociation atom), 1..8 B2 region
// of the last charge exchange. Per origin: weight, energy, reflection, incidence angle histogram,
// path length since the last CX, angle between (hit - last CX point) and the face normal.
constexpr int kOrigins = 9, kAngleBins = 9;
struct WideOriginTally
{
    double weight = 0., energy = 0., reflection = 0., path = 0., approach_angle = 0., reflected = 0.;
    std::array<double, kAngleBins> angle{};
};
std::vector<std::array<WideOriginTally, kOrigins>> wide_origin;
std::vector<WideIncidentTally> wide_incident;

void tallyWideIncident()
{
    if (!WideGridMode || MeshMode != 3 || InterscePoint[0][4] != 1)
        return;
    const int target = static_cast<int>(InterscePoint[0][3]);
    if (target < 0 || target >= TargetCount())
        return;
    if (wide_incident.size() < static_cast<std::size_t>(TargetCount()))
        wide_incident.resize(TargetCount());
    WideIncidentTally &t = wide_incident[target];
    const double weight = P->DiagnosticWeight();
    if (P == &D)
    {
        const double energy = 1.5 * P->Tn();
        const double reflection = K_DWTrimReflection == 1 && energy >= DWTrimERMIN
            ? std::min(TargetRecyclingCoefficient(target),
                       DSurfaceTrimFor(1, target).ReflectionProbability(energy, P->CalAngle(target)))
            : 0.;
        t.d_weight += weight;
        t.d_energy += weight * energy;
        t.d_reflection += weight * reflection;

        if (wide_origin.size() < static_cast<std::size_t>(TargetCount()))
            wide_origin.resize(TargetCount());
        int origin = 0;
        if (P->HasLastCx())
            origin = std::max(0, std::min(kOrigins - 1, Grid4.wide_cell_region(P->LastCxCell())));
        WideOriginTally &o = wide_origin[target][origin];
        const double angle = P->CalAngle(target);
        o.weight += weight;
        o.energy += weight * energy;
        o.reflection += weight * reflection;
        o.angle[std::max(0, std::min(kAngleBins - 1, static_cast<int>(angle / 10.)))] += weight;
        if (P->HasLastCx())
        {
            o.path += weight * P->PathFromLastCx();
            if (P->ReflectionsSinceLastCx() > 0)
                o.reflected += weight;
            // direction from the last CX point to the hit point versus the inward face normal
            const auto tangent = Grid4.InwardTargetTangent(target);
            const double dx = InterscePoint[0][1] - P->LastCxR();
            const double dz = InterscePoint[0][2] - P->LastCxZ();
            const double length = std::hypot(dx, dz);
            if (length > 0.)
            {
                const double cosine = std::abs(dx * -tangent.second + dz * tangent.first) / length;
                o.approach_angle += weight * std::acos(std::min(1., cosine)) * 180. / M_PI;
            }
        }
    }
    else if (P == &D2)
        t.d2_weight += weight;
}

void recordDWallOrTargetImpact()
{
    if (P != &D)
        return;
    const int surface_type =
        static_cast<int>(InterscePoint[0][4]);
    const int surface_index =
        static_cast<int>(InterscePoint[0][3]);
    if (surface_type == 11)
    {
        P->RecordCxFate(HighEnergyCxFate::PhysicalWall);
        P->AddWallEro(surface_index);
    }
    else if (surface_type == 1)
    {
        P->RecordCxFate(HighEnergyCxFate::Target);
        P->AddTargetEro(surface_index);
    }
    else
        return;
    accumulateDWallOrTargetImpact();
}
}

void WriteWideIncidentAudit(const std::string &path)
{
    std::ofstream out(path);
    out << std::setprecision(12)
        << "target,label,D_incident_s-1,D_mean_energy_eV,D_mean_reflection_probability,D2_incident_s-1\n";
    for (int target = 0; target < TargetCount(); ++target)
    {
        const WideIncidentTally t = target < static_cast<int>(wide_incident.size())
            ? wide_incident[target] : WideIncidentTally{};
        out << target << ',' << Grid4.wide_target(target).label << ',' << t.d_weight << ','
            << (t.d_weight > 0. ? t.d_energy / t.d_weight : 0.) << ','
            << (t.d_weight > 0. ? t.d_reflection / t.d_weight : 0.) << ',' << t.d2_weight << '\n';
    }
}

void WriteWideIncidentOriginAudit(const std::string &path)
{
    std::ofstream out(path);
    out << std::setprecision(10) << "target,label,origin,weight_s-1,mean_energy_eV,mean_reflection,"
                                    "mean_path_since_cx_m,mean_approach_angle_deg,fraction_reflected_since_cx";
    for (int b = 0; b < kAngleBins; ++b)
        out << ",angle_" << 10 * b << "_" << 10 * (b + 1);
    out << '\n';
    for (int target = 0; target < static_cast<int>(wide_origin.size()); ++target)
        for (int origin = 0; origin < kOrigins; ++origin)
        {
            const WideOriginTally &o = wide_origin[target][origin];
            if (!(o.weight > 0.))
                continue;
            out << target << ',' << Grid4.wide_target(target).label << ',' << origin << ',' << o.weight << ','
                << o.energy / o.weight << ',' << o.reflection / o.weight << ',' << o.path / o.weight << ','
                << o.approach_angle / o.weight << ',' << o.reflected / o.weight;
            for (double a : o.angle)
                out << ',' << a;
            out << '\n';
        }
}

void WallReflect()
{
    // coeff_recyc is recycling from Wall & target, coeff_reflect is from Trim database
    double coeff_recyc, coeff_reflect;
    coeff_recyc = coeff_ercyc_wall;
    if (InterscePoint[0][4] == 1)
        coeff_recyc = TargetRecyclingCoefficient(static_cast<int>(InterscePoint[0][3]));
    tallyWideIncident();
    if (K_D2Flight && P->D2pOriginChannel() >= 1 && P->D2pOriginChannel() <= 2)
        D2.AuditD2pSecondaryDBoundaryHit(P->D2pOriginChannel(), (int)InterscePoint[0][4],
                                         P->Weight() * NumPar_now);

    if (MeshMode == 3 && InterscePoint[0][4] == 11)
    {
        const int wall = static_cast<int>(InterscePoint[0][3]);
        const int hit_path = InterscePoint[0][5] < 0. ? 1 : 0;
        const bool reflecting_side = P->RecordWallSideImpact(wall, hit_path);
        if (K_EireneWallSide == 1 && !reflecting_side)
        {
            recordDWallOrTargetImpact();
            P->SetWeight(0.);
            return;
        }
        if (K_EireneWallSide == 2 && !reflecting_side)
        {
            P->ContinueThroughBacksideWall();
            return;
        }
    }

    recordDWallOrTargetImpact();

    if (MeshMode == 3)
    {
        if (K_Wallelement == 1)
        {
            if (P == &H)
                coeff_reflect = H_W.n_RefCoeff(K_Reflect, 1.5 * P->Tn(), P->CalAngle((int)InterscePoint[0][3]));
            else if (P == &D)
            {
                const double angle = P->CalAngle((int)InterscePoint[0][3]);
                coeff_reflect = K_DWTrimReflection == 1
                                    ? (1.5 * P->Tn() >= DWTrimERMIN
                                           ? std::min(coeff_recyc, DSurfaceTrimFor((int)InterscePoint[0][4], (int)InterscePoint[0][3]).ReflectionProbability(1.5 * P->Tn(), angle))
                                           : 0.0)
                                    : D_W.n_RefCoeff(K_Reflect, 1.5 * P->Tn(), angle);
            }
            else if (P == &T)
                coeff_reflect = T_W.n_RefCoeff(K_Reflect, 1.5 * P->Tn(), P->CalAngle((int)InterscePoint[0][3]));
            else if (P == &H2 || P == &D2 || P == &T2)
                coeff_reflect = coeff_recyc;
        }
        else if (K_Wallelement == 2)
        {
            if (P == &H)
                coeff_reflect = H_C.n_RefCoeff(K_Reflect, 1.5 * P->Tn(), P->CalAngle((int)InterscePoint[0][3]));
            else if (P == &D)
                coeff_reflect = D_C.n_RefCoeff(K_Reflect, 1.5 * P->Tn(), P->CalAngle((int)InterscePoint[0][3]));
            else if (P == &T)
                coeff_reflect = T_C.n_RefCoeff(K_Reflect, 1.5 * P->Tn(), P->CalAngle((int)InterscePoint[0][3]));
            else if (P == &H2 || P == &D2 || P == &T2)
                coeff_reflect = coeff_recyc;
        }

        if (P == &H)
        {
            if (Tools::Random() > coeff_recyc)
            {
                P->SetWeight(0.);
                return;
            }
            // P->AddWallEro(InterscePoint[0][3]);
            if (Tools::Random() < coeff_reflect / coeff_recyc)
            {
                P->setfate(0, 15, InterscePoint[0][4]);
                P->Init(3, 0);
                // std::cout << P->V(0) << '\t' << P->V(1) << '\t' << P->V(2) << '\t' << P->ChargeTag() << endl;
                // P->track();
                if (P->Weight() == 0)
                    return;
            }
            else
            {
                H2.Particlefrom(&H, 0.5, 0);
                P = &H2;
                P->setfate(0, 16, InterscePoint[0][4]);
                P->Init(3, 1);
                // P->track();
                if (P->Weight() == 0)
                    return;
            }
        }
        else if (P == &D)
        {
            if (!(coeff_recyc > 0.) ||
                Tools::Random() > coeff_recyc)
            {
                P->SetWeight(0.);
                return;
            }

            if (Tools::Random() < coeff_reflect / coeff_recyc)
            {
                P->setfate(0, 15, InterscePoint[0][4]);
                P->Init(3, 0);
                // std::cout << P->V(0) << '\t' << P->V(1) << '\t' << P->V(2) << '\t' << P->ChargeTag() << endl;
                // P->track();
                if (P->Weight() == 0)
                    return;
            }
            else
            {
                D2.Particlefrom(&D, 0.5, 0);
                P = &D2;
                P->setfate(0, 16, InterscePoint[0][4]);
                P->Init(3, 1);
                // P->track();
                if (P->Weight() == 0)
                    return;
            }
        }
        else if (P == &T)
        {
            if (Tools::Random() > coeff_recyc)
            {
                P->SetWeight(0.);
                return;
            }
            // P->AddWallEro(InterscePoint[0][3]);
            if (Tools::Random() < coeff_reflect / coeff_recyc)
            {
                P->setfate(0, 15, InterscePoint[0][4]);
                P->Init(3, 0);
                // std::cout << P->V(0) << '\t' << P->V(1) << '\t' << P->V(2) << '\t' << P->ChargeTag() << endl;
                // P->track();
                if (P->Weight() == 0)
                    return;
            }
            else
            {
                P = &T2;
                P->Particlefrom(&T, 0.5, 0);
                P->setfate(0, 16, InterscePoint[0][4]);
                P->Init(3, 1);
                // P->track();
                if (P->Weight() == 0)
                    return;
            }
        }
        else if (P == &H2 || P == &D2 || P == &T2)
        {
            if (InterscePoint[0][4] == 11)
                P->AddWallEro(InterscePoint[0][3]);
            else if (InterscePoint[0][4] == 1)
            {
                P->recordTargetReturn(InterscePoint[0][3]);
                P->AddTargetEro(InterscePoint[0][3]);
            }
            if (Tools::Random() > coeff_recyc)
            {
                P->SetWeight(0.);
                return;
            }
            P->setfate(0, 15, InterscePoint[0][4]);
            P->Init(3, 1);
            // P->track();
            if (P->Weight() == 0)
                return;
        }
        else
        {
            P->setfate(0, 15, InterscePoint[0][4]);
            P->Init(3, 0);
            // P->track();
            if (P->Weight() == 0)
                return;
        }
    }
    else if (MeshMode == 1)
    {
        /*if (K_Puff[0] == 1)
        {
            if (InterscePoint[0][3] == 25 && InterscePoint[0][4] == 11)
                if (InterscePoint[0][1] < Wall[25][0] && InterscePoint[0][1] > 1.73496001)
                {
                    // coeff_recyc = coeff_puff;
                    P->Pump_add(0, (1 - coeff_recyc) * P->Weight() * NumPar_now);
                }
        }
        if (K_Puff[1] == 1)
        {
            if (InterscePoint[0][3] == 35 && InterscePoint[0][4] == 11)
                if (InterscePoint[0][1] < 1.3924100219726538 && InterscePoint[0][1] > Wall[36][0])
                {
                    // coeff_recyc = coeff_puff;
                    P->Pump_add(1, (1 - coeff_recyc) * P->Weight() * NumPar_now);
                }
        }*/
        if (K_Puff[2] == 1)
            if (InterscePoint[0][4] == 11 && (InterscePoint[0][3] == 49 || InterscePoint[0][3] == 58))
            {
                coeff_recyc = coeff_puff;
                if (InterscePoint[0][3] == 58 && InterscePoint[0][4] == 11)
                {
                }
                // std::cout << "coeff_puff: " << coeff_puff << endl;
            }
        if (K_Puff[3] == 1)
        {
            if (InterscePoint[0][3] == 37 && InterscePoint[0][4] == 11)
            {
                coeff_recyc = coeff_puff;
                P->Pump_add(1, (1 - coeff_recyc) * P->Weight() * NumPar_now);
            }
        }
        if (K_Puff[4] == 1)
        {
            if (InterscePoint[0][3] == 53 && InterscePoint[0][4] == 11)
            {
                coeff_recyc = coeff_puff;
                P->Pump_add(1, (1 - coeff_recyc) * P->Weight() * NumPar_now);
            }
        }

        if (K_Wallelement == 1)
        {
            if (P == &H)
                coeff_reflect = H_W.n_RefCoeff(K_Reflect, 1.5 * P->Tn(), P->CalAngle((int)InterscePoint[0][3]));
            else if (P == &D)
            {
                const double angle = P->CalAngle((int)InterscePoint[0][3]);
                coeff_reflect = K_DWTrimReflection == 1
                                    ? (1.5 * P->Tn() >= DWTrimERMIN
                                           ? std::min(coeff_recyc, DSurfaceTrimFor((int)InterscePoint[0][4], (int)InterscePoint[0][3]).ReflectionProbability(1.5 * P->Tn(), angle))
                                           : 0.0)
                                    : D_W.n_RefCoeff(K_Reflect, 1.5 * P->Tn(), angle);
            }
            else if (P == &T)
                coeff_reflect = T_W.n_RefCoeff(K_Reflect, 1.5 * P->Tn(), P->CalAngle((int)InterscePoint[0][3]));
            else if (P == &H2 || P == &D2 || P == &T2)
                coeff_reflect = coeff_recyc;
        }
        else if (K_Wallelement == 2)
        {
            if (P == &H)
                coeff_reflect = H_C.n_RefCoeff(K_Reflect, 1.5 * P->Tn(), P->CalAngle((int)InterscePoint[0][3]));
            else if (P == &D)
                coeff_reflect = D_C.n_RefCoeff(K_Reflect, 1.5 * P->Tn(), P->CalAngle((int)InterscePoint[0][3]));
            else if (P == &T)
                coeff_reflect = T_C.n_RefCoeff(K_Reflect, 1.5 * P->Tn(), P->CalAngle((int)InterscePoint[0][3]));
            else if (P == &H2 || P == &D2 || P == &T2)
                coeff_reflect = coeff_recyc;
        }

        // calculate the backscatting and particle recycling
        if (K_backScatter == 1)
        {
            if (P == &H)
            {
                if (Tools::Random() > coeff_recyc)
                {
                    P->SetWeight(0.);
                    return;
                }
                // P->AddWallEro(InterscePoint[0][3]);
                if (Tools::Random() < coeff_reflect / coeff_recyc)
                {
                    P->setfate(0, 15, InterscePoint[0][4]);
                    P->Init(3, 0);
                    // std::cout << P->V(0) << '\t' << P->V(1) << '\t' << P->V(2) << '\t' << P->ChargeTag() << endl;
                    // P->track();
                    if (P->Weight() == 0)
                        return;
                }
                else
                {
                    H2.Particlefrom(&H, 0.5, 0);
                    P = &H2;
                    P->setfate(0, 16, InterscePoint[0][4]);
                    P->Init(3, 1);
                    // P->track();
                    if (P->Weight() == 0)
                        return;
                }
            }
            else if (P == &D)
            {
                if (!(coeff_recyc > 0.) ||
                    Tools::Random() > coeff_recyc)
                {
                    P->SetWeight(0.);
                    return;
                }

                if (Tools::Random() < coeff_reflect / coeff_recyc)
                {
                    P->setfate(0, 15, InterscePoint[0][4]);
                    P->Init(3, 0);
                    // std::cout << P->V(0) << '\t' << P->V(1) << '\t' << P->V(2) << '\t' << P->ChargeTag() << endl;
                    // P->track();
                    if (P->Weight() == 0)
                        return;
                }
                else
                {
                    D2.Particlefrom(&D, 0.5, 0);
                    P = &D2;
                    P->setfate(0, 16, InterscePoint[0][4]);
                    P->Init(3, 1);
                    // P->track();
                    if (P->Weight() == 0)
                        return;
                }
            }
            else if (P == &T)
            {
                if (Tools::Random() > coeff_recyc)
                {
                    P->SetWeight(0.);
                    return;
                }
                // P->AddWallEro(InterscePoint[0][3]);
                if (Tools::Random() < coeff_reflect / coeff_recyc)
                {
                    P->setfate(0, 15, InterscePoint[0][4]);
                    P->Init(3, 0);
                    // std::cout << P->V(0) << '\t' << P->V(1) << '\t' << P->V(2) << '\t' << P->ChargeTag() << endl;
                    // P->track();
                    if (P->Weight() == 0)
                        return;
                }
                else
                {
                    P = &T2;
                    P->Particlefrom(&T, 0.5, 0);
                    P->setfate(0, 16, InterscePoint[0][4]);
                    P->Init(3, 1);
                    // P->track();
                    if (P->Weight() == 0)
                        return;
                }
            }
            else if (P == &H2 || P == &D2 || P == &T2)
            {
                if (InterscePoint[0][4] == 11)
                    P->AddWallEro(InterscePoint[0][3]);
                else if (InterscePoint[0][4] == 1)
                    P->AddTargetEro(InterscePoint[0][3]);
                if (Tools::Random() > coeff_recyc)
                {
                    P->SetWeight(0.);
                    return;
                }
                P->setfate(0, 15, InterscePoint[0][4]);
                P->Init(3, 1);
                // P->track();
                if (P->Weight() == 0)
                    return;
            }
            else
            {
                P->setfate(0, 15, InterscePoint[0][4]);
                P->Init(3, 0);
                // P->track();
                if (P->Weight() == 0)
                    return;
            }
        }
        if (K_log)
        {
            if (P != &H && P != &H2 && P != &D && P != &D2 && P != &T && P != &T2)
            {
                Xlog << P->name() << '_' << P->Charge() << ' ' << P->X(0) << ", " << P->X(1) << ' ' << P->X(2) << endl;
                Vlog << P->name() << '_' << P->Charge() << ' ' << P->Vreal(0) << ' ' << P->Vreal(1) << ' ' << P->Vreal(2) << ' ' << P->Vreal(3) << ' ' << P->Vreal(7) << endl;
            }
        }
    }
}
