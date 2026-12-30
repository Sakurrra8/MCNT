#pragma once
#include <iostream>
#include <cstdint>
#include <fstream>
#include <sstream>
#include <vector>
// #include <string.h>
#include <string>
#include <cassert>
#include <malloc.h>
#include <unistd.h>
#include <iomanip>
#include <math.h>
#include <array>
#include <map>
#include "float.h"
#include "Reflect.h"
#include "EIRENE.h"
#include "ADAS.h"
#include "Grid.h"
#include "WallImpactTracker.h"
#include "TargetLaunchSpectrum.h"
#include "WallEro.h"
#include "utils.h"
// #include <sys/stat.h>
// #include <sys/types.h>
// #include <dirent.h>
// #include <stdio.h>
// #include <stdint.h>
#include "H5Cpp.h"
#include "hdf5.h"
// #include <stdlib.h>

#define Hmass 1.674e-27
#define Dmass 3.34e-27
#define Tmass 5.010e-27
#define H2mass 3.348e-27
#define D2mass 6.695e-27
#define T2mass 1.002e-26
#define CD4mass 2.665e-26
#define CD3mass 2.498e-26
#define CD2mass 2.330e-26
#define CD1mass 2.163e-26
#define Cmass 1.99518e-26
#define Armass 6.6359e-26
#define pi 3.14159265
#define qe 1.602e-19
#define e 2.71828

// Compile-time capacity of the per-cell tally arrays. The classical EAST B2 grid is 98 x 38;
// the wide-grid build (make WIDE=1) stores B2 cell c at (c, 0) and sets these via -D flags.
#ifndef NT_POLOIDAL_GRID
#define NT_POLOIDAL_GRID 98
#endif
#ifndef NT_RADIAL_GRID
#define NT_RADIAL_GRID 38
#endif
#ifndef NT_MAX_TARGETS
#define NT_MAX_TARGETS 80
#endif
constexpr int N_POLOIDAL_GRID = NT_POLOIDAL_GRID;
constexpr int N_RADIAL_GRID = NT_RADIAL_GRID;
constexpr int N_MAX_TARGETS = NT_MAX_TARGETS;
constexpr double D2pMaxAllowedSpeed = 1.0e6;

using namespace std;
using namespace H5;
using namespace eirene;

void Initialize(int Input, char *settingfile[]);
void Read();
void Prepare();
void Moncar();
void SampleDTargetSourcesOnly(int histories_per_stratum);
void SampleDSourceFirstEvents(int histories_per_stratum, bool cx_probe = false,
                             bool cx_pair = false, int replicates = 1);
int RunDSourceFirstEvents(int argc, char *argv[]);
void TargetSourceDiagnosticsOutput();
extern TargetLaunchSpectrum D_TargetLaunchSpectrum, D2_TargetLaunchSpectrum;
void Output();
void Dump_2D_Global(double Var[N_POLOIDAL_GRID][N_RADIAL_GRID], string name);
void flight(int i, int j, std::uint64_t history_id);
double Xrecycling(double rand_, int a, int b);
void read_extend_plasma();

////Plasma and device parameter
extern int N_poloidal, N_radial;

#define poloidalLastIndex() (N_poloidal - 2)
#define radialLastIndex() (N_radial - 2)
#define gridCellCount() (N_poloidal * N_radial)
#define gridIndex2D(i, j) ((i) * N_radial + (j))

// Grid topology. 0: classical structured B2 grid (N_poloidal x N_radial);
// 1: SOLPS-ITER wide grid, B2 cell c at (c, 0), recycling faces from wide/targets.txt.
extern int WideGridMode;
// Target (recycling surface) helpers valid for both topologies.
int TargetCount();
bool TargetIsInner(int target);
const char *TargetSideName(int target); // "IT", "OT" or "MCW" (wide-grid wall faces)
int TargetLocalIndex(int target);       // radial index (classical) or target index (wide)
void TargetGuardCell(int target, int &i, int &j); // cell holding the target-face plasma state
void TargetInnerCell(int target, int &i, int &j); // first real cell in front of the target
bool IsRealCell(int i, int j);                    // excludes B2 guard cells
// Index ranges of the real (non-guard) B2 cells, for loops over physical cells.
int RealCellBeginI();
int RealCellEndI();
int RealCellBeginJ();
int RealCellEndJ();
void ResizeTargetArrays();
// Particle recycling coefficient (1 - pumping albedo loss) of a target face; wide-grid
// faces take WallLabelRecycling <label> <R> from the setting file when given.
double TargetRecyclingCoefficient(int target);
extern std::map<int, double> WideLabelRecycling;
extern int PuffWallSegment; // wall_segment.txt segment used by the D2/T2 puff (Init k == 8)

// TRIM reflection data of one surface, following EIRENE REFLC1: when no table exists for the
// surface material, the table with the closest reduced-energy factor is used and the incident
// energy is scaled by EFCT = EREDUC/ERDC before the lookup (reflected energy scaled back).
struct DSurfaceTrim
{
    const DWTrimReflection *table = nullptr;
    double energy_scale = 1.0;
    double ReflectionProbability(double energy_eV, double angle_deg) const
    {
        return table->ReflectionProbability(energy_eV * energy_scale, angle_deg);
    }
    double MeanReflectedEnergy(double energy_eV, double angle_deg) const
    {
        return table->MeanReflectedEnergy(energy_eV * energy_scale, angle_deg) / energy_scale;
    }
    DWReflectionSample Sample(double energy_eV, double angle_deg, double xi_energy, double xi_polar,
                              double xi_azimuth, double minimum_energy_eV = 0.0) const
    {
        DWReflectionSample sample = table->Sample(energy_eV * energy_scale, angle_deg, xi_energy,
                                                  xi_polar, xi_azimuth, minimum_energy_eV);
        sample.energy_eV /= energy_scale;
        return sample;
    }
};
// surface_type 1: target index (wide grid: B2 face); other surfaces use DWTrimDatabase unscaled.
DSurfaceTrim DSurfaceTrimFor(int surface_type, int surface_index);
// Wide grid: WallLabelSurface <label> <EIRENE ZNML> <RECYCT>, TrimTables <file> ...
extern std::map<int, int> WideLabelMaterial;
extern std::vector<std::string> ExtraTrimTables;
void SetupWideSurfaceModels();
// Volume model of the triangles/cells. 0: toroidal, V = 2 pi R A (default). > 0: cylinder of this
// length [m], V = A L, as EIRENE with NLTRZ (translational symmetry); nt's straight-line neutral
// kinematics is the cylinder one. Setting: ToroidalGeometry toroidal | cylinder <L_m> (MeshMode 3, classical or wide grid).
extern double CylinderLength;
extern bool K_log, StepLog, K_H2_elastic, K_EcrossBDrift, backGridBoundry, K_H, K_D, K_T;
extern bool K_BenchmarkCore;
extern int K_CX_impurity, K_C, K_ReflectDirection, K_Reflect, K_DWTrimReflection, K_Prob, K_back, K_dn, K_CX_DT, K_DT, K_flight, K_GRID, K_Pump, K_test1, K_test2, K_test3, K_Tn, K_Vi, K_Wallelement;
extern int numPar_flight, numPar_flight_Target, IfOut, K_Recyc, K_Rec, K_Maxwell, K_Ar, K_abnormal_transport, K_D2Flight, D2ElasticModel, K_database_Pra, K_mu, K_PartoPar;
extern std::array<int, 5> K_Puff;
extern int K_database, Num_Reflect, Num_Reflect_Core, numPar_flight_CD4, K_Ei, K_WallRefl, K_backScatter, K_MarColl, K_Methane, numPar_flight_D2, numPar_flight_T2;
extern int NNCollisionModel;
extern int K_T_array, K_NNCs, K_Roulette, K_Splitting, K_DWTargetActualAngle, K_DTargetSourceMode;
extern int K_WSputterDiagnostics;
// 1: also tally reaction rates with the track-length estimator (SnTL_* outputs)
extern int K_TrackLengthSources;
extern int DCxProductSampling;
extern int TrackLengthAuditMode;
extern int K_EireneWallSide;
extern int K_DBoundarySource, DBoundaryLaunchModel, numPar_flight_DBoundary;
extern int DTargetIncidentModel, DTargetIncidentSamples;
extern int K_H5Output, WallH5Level, WallH5ChunkRows, WallH5Compression;
// wall-impact histogram range; impacts above the maximum pile up in the last bin,
// so a benchmark that needs the tail resolved raises it instead of reading that bin
extern int WallHistEnergyBins;
extern double WallHistEnergyMaxEV;
extern int MCMode, MCPilotHistories, MCMinHistoriesPerStratum;
extern int MCMinPilotNonzero, MCMinProductionNonzero, MCMaxPilotHistories;
extern int HistoryThreads;
extern double MCHighEnergyThresholdEV, MCVarianceFloor;
extern std::uint64_t RandomSeed;
extern std::string MCObjective, OutputMode, SettingFilePath, CodeVersion;
extern int MaxSplit, MaxSplitDepth;
extern int ImportanceMainPoloidalBegin, ImportanceMainPoloidalEnd;
extern double dt, Te_core, ne_core, NumPar_now, Tn_core, T_N, T_wall, DWTrimERMIN, Num_D2_pump, Num_T2_pump, coefficient_D, coefficient_T;
extern double D2SurfaceTemperatureEV, D2InterfaceEWALLEV;
extern double Num_CD4_pump, t_max, Ratio_T, Ratio_D_Coll, Ratio_T_Coll, Ratio_DT_Coll, coeff_puff;
extern double EireneRateArgumentScale, EireneElectronTemperatureScale, EireneHeavyEnergyScale;
extern double W_RouletteMin, W_RouletteTarget, W_SplitMax, W_SplitTarget, W_SplitMin;
extern double DTargetSheathFactor;
extern std::array<double, 3> RegionImportance;
// Weight window by region and energy (K_WeightWindow 1); see Particle::ApplyWeightWindow
extern int K_WeightWindow;
extern double WWDivertorImportance, WWHighEnergyEV, WWHighEnergyImportance;
// Histogram of the atomic CX count at D atom ionization, by primary source (K_CxCountAtIonization 1)
extern int K_CxCountAtIonization;
extern unsigned long long RouletteTrials, RouletteSurvived, RouletteKilled;
extern unsigned long long SplitEvents, SplitChildrenCreated, SplitSuppressedByMinWeight;
extern unsigned long long SplitSuppressedByDepth, SplitMaxPendingStates;
extern unsigned long long ImportanceRouletteTrials, ImportanceRouletteSurvived;
extern unsigned long long ImportanceRouletteKilled;
extern double DTmass, D2Tmass, DT2mass, HH2mass, DD2mass, TT2mass, H2H2mass, D2D2mass, T2T2mass;
extern double Dn[N_RADIAL_GRID];

extern int MeshMode;
extern std::string DWTrimDatabase, DBoundaryFluxFile;
// Material wall polygon relative to Casepath (setting WallSegmentFile); default shapedata/wall_segment.txt
extern std::string WallSegmentFile;
// Diagnostic counting line Z = CutPlaneZ [m] (NaN: off), split into HFS/LFS at R = CutPlaneRSplit [m]
extern double CutPlaneZ, CutPlaneRSplit;

// 三维网格
extern std::vector<std::vector<std::vector<double>>> Grid;
extern std::vector<std::vector<std::vector<double>>> B;

// 真空区域参数
extern double Te_vacuum, ne_vacuum;

// 二维场量
extern std::vector<std::vector<double>> ne, Te, Ti, Te_coll, Ti_coll;

// 1 原子态密度
extern std::vector<std::vector<double>> n_H_1, n_D_1, n_T_1;

// H 相关
extern std::vector<double> n_H_0_Tri, T_H_0_Tri, T_H2_0_Tri, n_H2_0_Tri;
extern std::vector<std::vector<double>> ua_H_0_Tri, ua_H2_0_Tri;
extern std::vector<std::vector<double>> n_H_0, T_H_0, T_H2_0, n_H2_0;
extern std::vector<std::vector<double>> n_H2_1, ua_H_1;
extern std::array<double, 3> V_H_1_now, V_H_0_now, V_H2_0_now; // 原来是固定长度 3 的数组
extern std::vector<std::vector<double>> Vi_H, Ti_H_thermal;

// D 相关
extern std::vector<double> n_D_0_Tri, T_D_0_Tri, T_D2_0_Tri, n_D2_0_Tri;
extern std::vector<std::vector<double>> ua_D_0_Tri, ua_D2_0_Tri;
extern std::vector<std::vector<double>> n_D_0, T_D_0, T_D2_0, n_D2_0;
extern std::vector<std::vector<double>> n_D2_1, ua_D_1;
extern std::array<double, 3> V_D_1_now, V_D_0_now, V_D2_0_now; // 原来是固定长度 3 的数组
extern std::vector<std::vector<double>> Vi_D, Ti_D_thermal;

// T 相关
extern std::vector<double> n_T_0_Tri, T_T_0_Tri, T_T2_0_Tri, n_T2_0_Tri;
extern std::vector<std::vector<double>> ua_T_0_Tri, ua_T2_0_Tri;
extern std::vector<std::vector<double>> n_T_0, T_T_0, T_T2_0, n_T2_0;
extern std::vector<std::vector<double>> n_T2_1, ua_T_1;
extern std::array<double, 3> V_T_1_now, V_T_0_now, V_T2_0_now;
extern std::vector<std::vector<double>> Vi_T, Ti_T_thermal;

// 几何参数
extern std::vector<std::vector<double>> Volume, Area;

// 磁场
extern std::vector<std::vector<double>> Btot, Btor, Brad, Bpol;

// 电场与漂移速度
extern std::vector<std::vector<double>> Erad, Epol, Etor, vdEp, vdEr;
extern std::vector<std::vector<double>> epx, epy, erx, ery;

// 其它物理量分量
extern std::vector<std::vector<double>> crx, cry;
extern std::vector<std::vector<double>> dTip, dTir, dTix, dTiy, dTiz;

extern std::vector<double> V_1, V_2;

// extern double step_now;
// extern double cosang[410], sinang[410];
extern int num_CoreBoundry, num_GridBoundry, num_PFRBoundry;
extern double CoreBoundry[55][2], GridBoundry[100][2], PFRBoundry[55][2]; //, cosCore[60], sinCore[60];
extern std::vector<double> NumPar_H_recyc, Tn_H_recyc, NumPar_H2_recyc;
extern std::vector<double> NumPar_D_recyc, Tn_D_recyc, NumPar_D2_recyc;
extern std::vector<double> DTargetIncidentAngle;
extern std::vector<double> DTargetFastProbability, DTargetMeanIncidentEnergy;
extern std::vector<double> DTargetMeanReflectedEnergy;
extern std::vector<double> DTargetMeanWSputterYield;
extern std::vector<double> NumPar_T_recyc, Tn_T_recyc, NumPar_T2_recyc;
extern double Ei_Dion[N_MAX_TARGETS], InterscePoint[10][6], coeff_recyc_target, coeff_ercyc_wall;
// extern vector<double> S_target, S_wall;
extern double NumPar_wall_H[N_MAX_TARGETS], NumPar_wall_D[N_MAX_TARGETS], NumPar_wall_T[N_MAX_TARGETS];
//  extern double Xrecyc[80][2]; //, theta[80][2];
extern string name_Xlog, name_Vlog, Outputpath, Inputpath, Casepath, Databasepath;

extern std::ofstream Xlog;
extern std::ofstream Vlog;

/*extend_mesh*/
/*extern double dnx;
extern double dny;
extern int Nbc;
extern int sp_Ntotal;*/

extern vector<vector<double>> fnax_e;
extern vector<vector<double>> ne_e;
extern vector<vector<double>> ni_e;
extern vector<vector<double>> Te_e;
extern vector<vector<double>> Ti_e;
extern vector<vector<double>> dTip_e;
extern vector<vector<double>> dTir_e;
extern vector<vector<double>> ua_e;
extern vector<vector<double>> duap_e;
extern vector<vector<double>> Ex_e;
extern vector<vector<double>> Ey_e;
extern vector<vector<double>> Ez_e;
extern vector<vector<double>> Bp_e;
extern vector<vector<double>> Br_e;
extern vector<vector<double>> Bz_e;
extern vector<vector<double>> BB_e;
extern vector<vector<double>> dBp_e;
extern vector<vector<double>> eBx_e;
extern vector<vector<double>> eBy_e;
extern vector<vector<double>> eBz_e;

/// ADAS Reading preparation
extern ADAS SCD12_H; // Effective Ionisation Coefficients
extern ADAS ACD12_H; // Effective Recombination Coefficients
extern ADAS CCD96_D; // D-D Effective CX Coefficients
extern ADAS PLT12_H; // Line Emission from excitation
extern ADAS PRB12_H; // Recombination and Bremsstrahlung
extern ADAS PRC96_D; // Charge exchange
extern ADAS SCD96_T;
extern ADAS ACD96_T;
extern ADAS CCD96_T;
extern ADAS CCD96_H;
extern ADAS PLT96_T;
extern ADAS PRB96_T;
extern ADAS PRC96_T;
extern ADAS PRC96_H;
extern ADAS PLS96_T;
extern ADAS PLS89_H;

extern ADAS SCD96_He; // Effective Ionisation Coefficients
extern ADAS SCD96_He; // Effective Ionisation Coefficients
extern ADAS ACD96_He; // Effective Recombination Coefficients
extern ADAS CCD96_He; // D-D Effective CX Coefficients
extern ADAS PLT96_He; // Line Emission from excitation
extern ADAS PRB96_He; // Recombination and Bremsstrahlung Radiation
extern ADAS PRC96_He; // D-D Effective CX Radiation

extern ADAS SCD96_C;  // Effective Ionisation Coefficients
extern ADAS ACD96_C;  // Effective Recombination Coefficients
extern ADAS CCD96_C;  // D-D Effective CX Coefficients
extern ADAS PLT96_C;  // Line Emission from excitation
extern ADAS PRB96_C;  // Recombination and Bremsstrahlung Radiation
extern ADAS PRC96_C;  // D-D Effective CX Radiation
extern ADAS SCD89_Ar; // Effective Ionisation Coefficients
extern ADAS ACD89_Ar; // Effective Recombination Coefficients
extern ADAS CCD89_Ar; // D-D Effective CX Coefficients
extern ADAS PLT89_Ar; // Line Emission from excitation
extern ADAS PRB89_Ar; // Recombination and Bremsstrahlung Radiation
extern ADAS PRC89_Ar; // D-D Effective CX Radiation

extern ADAS SCD89_B;
extern ADAS ACD89_B;
extern ADAS SCD96_Li;
extern ADAS ACD96_Li;

extern double H_W_n_a[4], H_W_E_a[4], H_W_n_b[6], H_W_E_b[6], H_W_epsilon_L;
extern double D_W_n_a[4], D_W_E_a[4], D_W_n_b[6], D_W_E_b[6], D_W_epsilon_L;
extern double T_W_n_a[4], T_W_E_a[4], T_W_n_b[6], T_W_E_b[6], T_W_epsilon_L;
extern double H_C_n_a[4], H_C_E_a[4], H_C_n_b[6], H_C_E_b[6], H_C_epsilon_L;
extern double D_C_n_a[4], D_C_E_a[4], D_C_n_b[6], D_C_E_b[6], D_C_epsilon_L;
extern double T_C_n_a[4], T_C_E_a[4], T_C_n_b[6], T_C_E_b[6], T_C_epsilon_L;
extern double H_Be_n_a[4], H_Be_E_a[4], H_Be_n_b[6], H_Be_E_b[6], H_Be_epsilon_L;
extern double D_Be_n_a[4], D_Be_E_a[4], D_Be_n_b[6], D_Be_E_b[6], D_Be_epsilon_L;
extern double T_Be_n_a[4], T_Be_E_a[4], T_Be_n_b[6], T_Be_E_b[6], T_Be_epsilon_L;
extern Reflect H_W;
extern Reflect D_W;
extern Reflect T_W;
extern Reflect H_C;
extern Reflect D_C;
extern Reflect T_C;
extern Reflect H_Be;
extern Reflect D_Be;
extern Reflect T_Be;
extern Reflect Ar_W;
extern Reflect He_W;
extern DWTrimReflection D_W_Trim;

extern ofstream out;

enum EireneFit
{
    EIRENE_H0,
    EIRENE_H1,
    EIRENE_H2,
    EIRENE_H3,
    EIRENE_H4,
    EIRENE_H5,
    EIRENE_H6,
    EIRENE_H7,
    EIRENE_H8,
    EIRENE_H9,
    EIRENE_H10
};
/// EIRENE
extern EIRENE R3_2_3r_H4;  // MAR via H2+
extern EIRENE R3_2_3d_H4;  // MAD via H2+
extern EIRENE R3_2_3i_H4;  // MAI via H2+
extern EIRENE R2_2_17r_H4; // MAR via H-
extern EIRENE R2_2_17d_H4; // MAD via H-
extern EIRENE R2_2_5_H4;   //$ e + H_2 = e + H + H$
extern EIRENE R2_2_14_H2;
extern EIRENE R2_2_14_H4; //$ e + H_2^+ = H + H  $
extern EIRENE R2_2_14_H8; //$ e + H_2^+(v) = H(1s) + H^*(n)   (v=0-9, n \ge 2) $
extern EIRENE R2_2_9_H4;  //$ e + H_2 = 2e + H_2^+  $
extern EIRENE R2_1_5_H4;  //$ H + e = H^+ + 2e $
extern EIRENE R2_1_5_H10; //$ e + H = H^+ + 2e $
extern EIRENE R2_1_8_H4;  //$ H^+ + e = H(1s) $
extern EIRENE R2_1_8_H10; //$ H^+ + e = H(1s) $
extern EIRENE R2_2_5g_H4; //$ e + H_2 = e + H + H  $
extern EIRENE R2_2_10_H4; //$ e + H_2 = 2e + H + H^+  $
extern EIRENE R3_2_3_H2;  //$ p + H_2 = H + H_2^+  $
extern EIRENE R3_2_3_H3;  //$ p + H_2(v) = H + H_2^+  $
extern EIRENE R3_1_8_H3;  //$ p + H(1s) = H(1s) + p   $
extern EIRENE R0_3T_H0;   //$ p + H_2 = p + H_2 ,\ $ interaction potential
extern EIRENE R0_3T_H1;   //$ p + H_2 = p + H_2 ,\ $ total cross section
extern EIRENE R0_3T_H3;   //$ p + H_2 = p + H_2 ,\ $  elastic
extern EIRENE R0_3D_H3;   //$ p + H_2 = p + H_2 ,\ $  elastic
extern EIRENE R2_2_12_H4; //$ e + H_2^+ = e + H + H^+  $
extern EIRENE R2_2_11_H4; //$ e + H_2^+ = 2e + H^+ + H^+ $
extern EIRENE R2_2_17_H2; //
extern EIRENE R7_2_3a_H4;
extern EIRENE R7_2_3b_H4;

extern EIRENE R5_3_1_H3; //$ He+ + He = He + He+

extern EIRENE RM_2_1;
extern EIRENE RM_2_2;
extern EIRENE RM_2_3;
extern EIRENE RM_2_4;
extern EIRENE RM_2_5;
extern EIRENE RM_2_8;
extern EIRENE RM_2_9;
extern EIRENE RM_2_10_1;
extern EIRENE RM_2_10_2;
extern EIRENE RM_2_11;
extern EIRENE RM_2_12;
extern EIRENE RM_2_13;
extern EIRENE RM_2_14;
extern EIRENE RM_2_23;
extern EIRENE RM_3_1_1;
extern EIRENE RM_3_1_2;
extern EIRENE RM_3_1_3;
extern EIRENE RM_3_1_4;
extern EIRENE RM_3_2;
extern EIRENE RM_2_15_1;
extern EIRENE RM_2_15_2;
extern EIRENE RM_2_16_1;
extern EIRENE RM_2_16_2;
extern EIRENE RM_2_17_1;
extern EIRENE RM_2_17_2;
extern EIRENE RM_2_18_1;
extern EIRENE RM_2_18_2;
extern EIRENE RM_2_19_1;
extern EIRENE RM_2_19_2;
extern EIRENE RM_2_20;
extern EIRENE RM_2_21;
extern EIRENE RM_2_22;

extern EIRENE R_H_H;
extern EIRENE R_H2_H2;
extern EIRENE R_H_H2;
extern EIRENE R_H2_H;

extern vector<WallEro> AlltoWall_;
extern vector<WallEro> CXtoWall_;
extern vector<WallEro> RectoWall_;
extern vector<WallEro> AlltoTarget_;
extern vector<WallEro> CXtoTarget_;
extern vector<WallEro> RectoTarget_;
extern vector<WallEro> AlltoPlasmaBoundary_;
extern vector<WallEro> CXtoPlasmaBoundary_;
extern vector<WallEro> RectoPlasmaBoundary_;

extern ThreadLocalWallImpactTracker D_W_sputtered;

extern GRID Grid1;
extern Grid_extern Grid3;
extern TriMesh Grid4;
