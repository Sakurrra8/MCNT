#include "Global.h"

void Initialize(int Input, char *settingfile[])
{
  string Inputstring, line;
  double number_temp;
  std::ifstream In;
  SettingFilePath = Input > 1 ? settingfile[1] : "";
  In.open(settingfile[1], std::ios::in); // ios::in means read
  if (!In.is_open())
  {
    std::cerr << "This file READING for setting.log have some problem!!!\n";
  }
  // std::cout << settingfile << " " << "Successfully read" << endl;
  std::getline(In, line);
  In >> Inputstring >> Inputpath;
  std::getline(In, line);
  In >> Inputstring >> Casepath;
  std::getline(In, line);
  In >> Inputstring >> Outputpath;

  if (Input == 3)
  {
    Outputpath = settingfile[2];
  }

  Databasepath = Inputpath + "database/";
  std::getline(In, line);
  std::streampos after_output = In.tellg();
  if (In >> Inputstring)
  {
    if (Inputstring == "Databasepath")
    {
      In >> Databasepath;
      std::getline(In, line);
    }
    else
    {
      In.clear();
      In.seekg(after_output);
    }
  }
  In >> Inputstring >> N_poloidal;
  std::getline(In, line);
  In >> Inputstring >> N_radial;
  /// read the N_Trimesh

  const int P = N_poloidal;
  const int R = N_radial;
  // Per-triangle background arrays (*_Tri) are sized in Read() once the mesh is loaded.

  // 三维：Grid[P][R][8]，B[P][R][4]
  Grid.assign(P,
              std::vector<std::vector<double>>(R, std::vector<double>(8, 0.0)));
  B.assign(P, std::vector<std::vector<double>>(R, std::vector<double>(4, 0.0)));

  // 二维：每个都是 [P][R]
  auto make2D = [&](std::vector<std::vector<double>> &a)
  {
    a.assign(P, std::vector<double>(R, 0.0));
  };

  make2D(ne);
  make2D(n_D_1);
  make2D(Te);
  make2D(Ti);
  // make2D(Te_coll);
  // make2D(Ti_coll);

  make2D(ua_D_1);
  make2D(Ti_D_thermal);

  make2D(n_D_0);
  make2D(T_D2_0);
  make2D(T_D_0);
  make2D(n_D2_0);
  make2D(n_D2_1);
  make2D(Vi_D);

  make2D(Volume);
  make2D(Area);
  make2D(Btot);
  make2D(Btor);
  make2D(Brad);
  make2D(Bpol);
  make2D(Erad);
  make2D(Epol);
  make2D(Etor);
  make2D(vdEp);
  make2D(vdEr);

  if (N_poloidal > N_POLOIDAL_GRID || N_radial > N_RADIAL_GRID)
    throw std::runtime_error("N_poloidal x N_radial exceed the compiled grid capacity " +
                             std::to_string(N_POLOIDAL_GRID) + " x " + std::to_string(N_RADIAL_GRID) +
                             " (wide grids need the WIDE=1 build)");
  // Classical target arrays; the wide grid resizes them after reading wide/targets.txt.
  ResizeTargetArrays();

  std::getline(In, line);
  In >> Inputstring >> K_log;
  // std::cout << K_log << endl;
  std::getline(In, line);
  In >> Inputstring >> StepLog;
  // std::cout << StepLog << endl;
  std::getline(In, line);
  In >> Inputstring >> K_H2_elastic;
  // std::cout << K_H2_elastic << endl;
  std::getline(In, line);
  In >> Inputstring >> K_EcrossBDrift;
  // std::cout << K_EcrossBDrift << endl;
  std::getline(In, line);
  In >> Inputstring >> K_Recyc;
  // std::cout << K_Recyc << endl;
  std::getline(In, line);
  In >> Inputstring >> K_Rec;
  // std::cout << K_Rec << endl;
  std::getline(In, line);
  In >> Inputstring >> K_Methane;
  // std::cout << K_Methane << endl;
  std::getline(In, line);
  In >> Inputstring >> K_C;
  // std::cout << K_C << endl;
  std::getline(In, line);
  In >> Inputstring >> K_Ar;
  // std::cout << K_Ar << endl;
  std::getline(In, line);
  In >> Inputstring >> K_database;
  // std::cout << K_database << endl;
  std::getline(In, line);
  In >> Inputstring >> K_database_Pra;
  // std::cout << K_database_Pra << endl;
  std::getline(In, line);
  In >> Inputstring >> K_Maxwell;
  // std::cout << K_Maxwell << endl;
  std::getline(In, line);
  In >> Inputstring >> K_Ei;
  // std::cout << K_Ei << endl;
  std::getline(In, line);
  In >> Inputstring >> K_WallRefl;
  // std::cout << K_WallRefl << endl;
  std::getline(In, line);
  In >> Inputstring >> K_backScatter;
  // std::cout << K_backScatter << endl;
  std::getline(In, line);
  In >> Inputstring >> K_MarColl;
  // std::cout << K_MarColl << endl;
  std::getline(In, line);
  In >> Inputstring >> K_flight;
  // std::cout << K_flight << endl;
  std::getline(In, line);
  In >> Inputstring >> K_CX_impurity;
  // std::cout << K_CX_impurity << endl;
  std::getline(In, line);
  In >> Inputstring >> K_Puff[0] >> K_Puff[1] >> K_Puff[2] >> K_Puff[3] >>
      K_Puff[4];
  // std::cout << K_Puff[0] << '\t' << K_Puff[1] << endl;
  std::getline(In, line);
  In >> Inputstring >> K_D2Flight;
  // std::cout << K_D2Flight << endl;
  std::getline(In, line);
  In >> Inputstring >> K_abnormal_transport;
  // std::cout << K_abnormal_transport << endl;
  std::getline(In, line);
  In >> Inputstring >> K_Reflect;
  // std::cout << K_Reflect << endl;
  std::getline(In, line);
  In >> Inputstring >> K_ReflectDirection;
  // std::cout << K_ReflectDirection << endl;
  std::getline(In, line);
  In >> Inputstring >> backGridBoundry;
  std::getline(In, line);
  In >> Inputstring >> K_Prob;
  // std::cout << K_Prob << endl;
  std::getline(In, line);
  In >> Inputstring >> K_H;
  // std::cout << K_H << endl;
  std::getline(In, line);
  In >> Inputstring >> K_D;
  // std::cout << K_D << endl;
  std::getline(In, line);
  In >> Inputstring >> K_T;
  // std::cout << K_T << endl;
  std::getline(In, line);
  In >> Inputstring >> K_back;
  // std::cout << K_back << endl;

  // Optional named switch. A second pass keeps all existing positional setting
  // files backward compatible when this key is absent.
  bool puff_segment_set = false;
  {
    std::ifstream option_stream(settingfile[1]);
    std::string option_name;
    std::string option_line;
    while (std::getline(option_stream, option_line))
    {
      std::istringstream option_input(option_line);
      if (!(option_input >> option_name))
        continue;
      if (option_name == "GridType")
      {
        std::string grid_type;
        option_input >> grid_type;
        if (grid_type == "wide")
          WideGridMode = 1;
        else if (grid_type == "classical")
          WideGridMode = 0;
        else
          throw std::runtime_error("GridType must be 'classical' or 'wide'");
      }
      else if (option_name == "WallLabelRecycling")
      {
        int label;
        double recycling;
        if (!(option_input >> label >> recycling) || recycling < 0. || recycling > 1.)
          throw std::runtime_error("WallLabelRecycling needs <B2 face label> <0..1>");
        WideLabelRecycling[label] = recycling;
      }
      else if (option_name == "K_TrackLengthSources")
        option_input >> K_TrackLengthSources;
      else if (option_name == "WallLabelSurface")
      {
        int label, znml;
        double recycling;
        if (!(option_input >> label >> znml >> recycling) || znml < 100 || recycling < 0. || recycling > 1.)
          throw std::runtime_error("WallLabelSurface needs <B2 face label> <EIRENE ZNML> <RECYCT 0..1>");
        WideLabelMaterial[label] = znml;
        WideLabelRecycling[label] = recycling;
      }
      else if (option_name == "ToroidalGeometry")
      {
        std::string model;
        option_input >> model;
        if (model == "toroidal")
          CylinderLength = 0.0;
        else if (model == "cylinder")
        {
          if (!(option_input >> CylinderLength) || !(CylinderLength > 0.))
            throw std::runtime_error("ToroidalGeometry cylinder needs a positive length [m]");
        }
        else
          throw std::runtime_error("ToroidalGeometry must be 'toroidal' or 'cylinder <L_m>'");
      }
      else if (option_name == "TrimTables")
      {
        std::string name;
        while (option_input >> name && name[0] != '#')
          ExtraTrimTables.push_back(name);
      }
      else if (option_name == "PuffWallSegment")
      {
        if (!(option_input >> PuffWallSegment))
          throw std::runtime_error("Invalid PuffWallSegment");
        puff_segment_set = true;
      }
      else if (option_name == "K_DWTrimReflection")
        option_input >> K_DWTrimReflection;
      else if (option_name == "SurfaceTemperature_eV")
        option_input >> T_wall;
      else if (option_name == "D2SurfaceTemperature_eV")
      {
        if (!(option_input >> D2SurfaceTemperatureEV))
          throw std::runtime_error("Invalid D2SurfaceTemperature_eV");
      }
      else if (option_name == "D2InterfaceEWALL_eV")
      {
        if (!(option_input >> D2InterfaceEWALLEV))
          throw std::runtime_error("Invalid D2InterfaceEWALL_eV");
      }
      else if (option_name == "DWTrimERMIN_eV")
        option_input >> DWTrimERMIN;
      else if (option_name == "DWTrimDatabase")
        option_input >> DWTrimDatabase;
      else if (option_name == "K_DWTargetActualAngle")
        option_input >> K_DWTargetActualAngle;
      else if (option_name == "K_EireneWallSide")
        option_input >> K_EireneWallSide;
      else if (option_name == "K_DTargetSourceMode")
        option_input >> K_DTargetSourceMode;
      else if (option_name == "DTargetIncidentModel")
        option_input >> DTargetIncidentModel;
      else if (option_name == "DTargetSheathFactor")
        option_input >> DTargetSheathFactor;
      else if (option_name == "DTargetIncidentSamples")
        option_input >> DTargetIncidentSamples;
      else if (option_name == "K_DBoundarySource")
        option_input >> K_DBoundarySource;
      else if (option_name == "DBoundaryLaunchModel")
        option_input >> DBoundaryLaunchModel;
      else if (option_name == "numPar_flight_DBoundary")
        option_input >> numPar_flight_DBoundary;
      else if (option_name == "DBoundaryFluxFile")
        option_input >> DBoundaryFluxFile;
      else if (option_name == "WallSegmentFile")
        option_input >> WallSegmentFile;
      else if (option_name == "CutPlaneZ")
        option_input >> CutPlaneZ;
      else if (option_name == "CutPlaneRSplit")
        option_input >> CutPlaneRSplit;
      else if (option_name == "K_Roulette")
        option_input >> K_Roulette;
      else if (option_name == "K_Splitting")
        option_input >> K_Splitting;
      else if (option_name == "K_WeightWindow")
        option_input >> K_WeightWindow;
      else if (option_name == "WWDivertorImportance")
        option_input >> WWDivertorImportance;
      else if (option_name == "WWHighEnergyEV")
        option_input >> WWHighEnergyEV;
      else if (option_name == "WWHighEnergyImportance")
        option_input >> WWHighEnergyImportance;
      else if (option_name == "K_CxCountAtIonization")
        option_input >> K_CxCountAtIonization;
      else if (option_name == "K_H5Output")
        option_input >> K_H5Output;
      else if (option_name == "WallH5Level")
        option_input >> WallH5Level;
      else if (option_name == "WallH5ChunkRows")
        option_input >> WallH5ChunkRows;
      else if (option_name == "WallHistEnergyBins")
        option_input >> WallHistEnergyBins;
      else if (option_name == "WallHistEnergyMaxEV")
        option_input >> WallHistEnergyMaxEV;
      else if (option_name == "WallH5Compression")
        option_input >> WallH5Compression;
      else if (option_name == "MCMode")
        option_input >> MCMode;
      else if (option_name == "MCPilotHistories")
        option_input >> MCPilotHistories;
      else if (option_name == "MCMinHistoriesPerStratum")
        option_input >> MCMinHistoriesPerStratum;
      else if (option_name == "MCMinPilotNonzero")
        option_input >> MCMinPilotNonzero;
      else if (option_name == "MCMinProductionNonzero")
        option_input >> MCMinProductionNonzero;
      else if (option_name == "MCMaxPilotHistories")
        option_input >> MCMaxPilotHistories;
      else if (option_name == "MCHighEnergyThresholdEV")
        option_input >> MCHighEnergyThresholdEV;
      else if (option_name == "MCVarianceFloor")
        option_input >> MCVarianceFloor;
      else if (option_name == "MCObjective")
        option_input >> MCObjective;
      else if (option_name == "RandomSeed")
        option_input >> RandomSeed;
      else if (option_name == "OutputMode")
        option_input >> OutputMode;
      else if (option_name == "HistoryThreads")
        option_input >> HistoryThreads;
      else if (option_name == "K_NNCs")
        option_input >> K_NNCs;
      else if (option_name == "NNCollisionModel")
        option_input >> NNCollisionModel;
      else if (option_name == "K_WSputterDiagnostics")
        option_input >> K_WSputterDiagnostics;
      else if (option_name == "DCxProductSampling")
        option_input >> DCxProductSampling;
      else if (option_name == "TrackLengthAuditMode")
        option_input >> TrackLengthAuditMode;
      else if (option_name == "D2ElasticModel")
        option_input >> D2ElasticModel;
      else if (option_name == "EireneRateArgumentScale")
      {
        option_input >> EireneRateArgumentScale;
        EireneElectronTemperatureScale = EireneRateArgumentScale;
        EireneHeavyEnergyScale = EireneRateArgumentScale;
      }
      else if (option_name == "EireneElectronTemperatureScale")
        option_input >> EireneElectronTemperatureScale;
      else if (option_name == "EireneHeavyEnergyScale")
        option_input >> EireneHeavyEnergyScale;
      else if (option_name == "W_RouletteMin")
        option_input >> W_RouletteMin;
      else if (option_name == "W_RouletteTarget")
        option_input >> W_RouletteTarget;
      else if (option_name == "W_SplitMax")
        option_input >> W_SplitMax;
      else if (option_name == "W_SplitTarget")
        option_input >> W_SplitTarget;
      else if (option_name == "W_SplitMin")
        option_input >> W_SplitMin;
      else if (option_name == "MaxSplit")
        option_input >> MaxSplit;
      else if (option_name == "MaxSplitDepth")
        option_input >> MaxSplitDepth;
      else if (option_name == "ImportanceOutside")
        option_input >> RegionImportance[0];
      else if (option_name == "ImportanceDivertor")
        option_input >> RegionImportance[1];
      else if (option_name == "ImportanceMainChamber")
        option_input >> RegionImportance[2];
      else if (option_name == "ImportanceMainPoloidalBegin")
        option_input >> ImportanceMainPoloidalBegin;
      else if (option_name == "ImportanceMainPoloidalEnd")
        option_input >> ImportanceMainPoloidalEnd;
    }
  }
  D2ElasticModel = std::clamp(D2ElasticModel, 0, 3);
  K_EireneWallSide = std::clamp(K_EireneWallSide, 0, 2);
  DTargetIncidentModel = std::clamp(DTargetIncidentModel, 0, 2);
  DTargetIncidentSamples = std::max(256, DTargetIncidentSamples);
  K_DBoundarySource = std::clamp(K_DBoundarySource, 0, 1);
  DBoundaryLaunchModel = std::clamp(DBoundaryLaunchModel, 0, 1);
  numPar_flight_DBoundary = std::max(0, numPar_flight_DBoundary);
  K_WSputterDiagnostics = std::clamp(K_WSputterDiagnostics, 0, 1);
  TrackLengthAuditMode = std::clamp(TrackLengthAuditMode, 0, 1);
  HistoryThreads = std::max(1, HistoryThreads);
  MCPilotHistories = std::max(0, MCPilotHistories);
  MCMinPilotNonzero = std::max(0, MCMinPilotNonzero);
  MCMinProductionNonzero =
      std::max(0, MCMinProductionNonzero);
  MCMaxPilotHistories =
      std::max(MCPilotHistories, MCMaxPilotHistories);
  MCHighEnergyThresholdEV =
      std::max(0.0, MCHighEnergyThresholdEV);
  MCVarianceFloor = std::max(0.0, MCVarianceFloor);
  if (MCMode < 0 || MCMode > 2)
    throw std::runtime_error(
        "MCMode must be 0 (ordinary), 1 (adaptive), or 2 "
        "(fixed EIRENE strata)");
  if (MCObjective != "W_sputter_physical_wall" &&
      MCObjective != "total_surface_flux" &&
      MCObjective != "physical_wall_flux")
    throw std::runtime_error(
        "MCObjective must be W_sputter_physical_wall, "
        "physical_wall_flux, or total_surface_flux");
  if (MCObjective == "W_sputter_physical_wall" &&
      !K_WSputterDiagnostics)
    throw std::runtime_error(
        "W_sputter_physical_wall requires K_WSputterDiagnostics=1");
  if (MCObjective == "W_sputter_physical_wall" &&
      MCMinProductionNonzero < 1)
  {
    std::cerr
        << "MCMinProductionNonzero=0 disables rare-event protection; "
           "forcing it to 1 for the W sputtering objective."
        << std::endl;
    MCMinProductionNonzero = 1;
  }
  if (OutputMode != "wall_only" &&
      OutputMode != "benchmark_core" &&
      OutputMode != "diagnostic" &&
      OutputMode != "legacy_full")
    throw std::runtime_error(
        "OutputMode must be wall_only, benchmark_core, diagnostic, "
        "or legacy_full");
  K_BenchmarkCore = OutputMode == "benchmark_core";
  if (K_BenchmarkCore)
    K_T_array = 0;
  if (!K_H2_elastic)
    D2ElasticModel = 0;
  std::cout << "D2ElasticModel: " << D2ElasticModel << std::endl;
  std::cout << "Additional-wall side model: "
            << (K_EireneWallSide == 0
                    ? "legacy two-sided surface model"
                    : K_EireneWallSide == 1
                          ? "EIRENE ILSIDE=1 strict back-side absorption"
                          : "one-sided wall with transparent back-side crossing")
            << std::endl;
  std::cout << "DTargetIncidentModel: " << DTargetIncidentModel
            << (DTargetIncidentModel == 1
                    ? " (EIRENE NEMODS=7 drifting flux plus sheath"
                    : DTargetIncidentModel == 2
                          ? " (normal monoenergetic sensitivity, target 3Ti+0.5Te+sheath"
                          : " (legacy mean energy/angle")
            << ", sheath="
            << (DTargetSheathFactor <= 0. ? "EIRENE dynamic" : "fixed")
            << ", factor=" << DTargetSheathFactor
            << ", averaging samples=" << DTargetIncidentSamples << ")"
            << std::endl;
  std::cout << "D boundary FNIY source: "
            << (K_DBoundarySource ? "on" : "off")
            << " (launch model=" << DBoundaryLaunchModel
            << (DBoundaryLaunchModel == 0 ? ", EIRENE surface recycling" :
                                             ", direct outward D sensitivity")
            << ", histories=" << numPar_flight_DBoundary
            << ", file=" << DBoundaryFluxFile << ")" << std::endl;
  std::cout << "W sputtering diagnostics: "
            << (K_WSputterDiagnostics ? "on" : "off") << std::endl;
  std::getline(In, line);
  In >> Inputstring >> K_dn;
  // std::cout << K_dn << endl;
  std::getline(In, line);
  In >> Inputstring >> Ratio_T;
  // std::cout << Ratio_T << endl;
  std::getline(In, line);
  In >> Inputstring >> K_CX_DT;
  // std::cout << K_CX_DT << endl;
  std::getline(In, line);
  In >> Inputstring >> K_DT;
  // std::cout << K_DT << endl;
  std::getline(In, line);
  In >> Inputstring >> K_Wallelement;
  // std::cout << K_Wallelement << endl;

  std::getline(In, line);
  In >> Inputstring >> dt;
  // std::cout << dt << endl;
  std::getline(In, line);
  In >> Inputstring >> t_max;
  // std::cout << t_max << endl;
  std::getline(In, line);
  In >> Inputstring >> numPar_flight;
  // std::cout << numPar_flight << endl;
  std::getline(In, line);
  In >> Inputstring >> numPar_flight_D2;
  // std::cout << numPar_flight_D2 << endl;
  std::getline(In, line);
  In >> Inputstring >> numPar_flight_T2;
  // std::cout << numPar_flight_T2 << endl;
  std::getline(In, line);
  In >> Inputstring >> numPar_flight_CD4;
  // std::cout << numPar_flight_CD4 << endl;
  std::getline(In, line);
  In >> Inputstring >> numPar_flight_Target;
  // std::cout << numPar_flight_Target << endl;
  std::getline(In, line);
  In >> Inputstring >> Num_D2_pump;
  // std::cout << Num_D2_pump << endl;
  std::getline(In, line);
  In >> Inputstring >> Num_T2_pump;
  // std::cout << Num_T2_pump << endl;
  std::getline(In, line);
  In >> Inputstring >> Num_CD4_pump;
  // std::cout << Num_CD4_pump << endl;
  std::getline(In, line);
  K_Pump = ((K_D && Num_D2_pump > 0. && numPar_flight_D2 > 0) ||
            (K_T && Num_T2_pump > 0. && numPar_flight_T2 > 0) ||
            (K_Methane && Num_CD4_pump > 0. && numPar_flight_CD4 > 0));
  In >> Inputstring >> coeff_recyc_target;
  // std::cout << coeff_recyc_target << endl;
  std::getline(In, line);
  In >> Inputstring >> coeff_ercyc_wall;
  // std::cout << coeff_ercyc_wall << endl;
  std::getline(In, line);
  In >> Inputstring >> coeff_puff;
  // std::cout << coeff_puff << endl;

  // Optional switches. Old setting files can omit these lines.
  bool mesh_mode_read = false;
  while (std::getline(In, line))
  {
    if (line.empty())
      continue;
    std::istringstream iss(line);
    iss >> Inputstring;
    if (Inputstring.empty() || Inputstring[0] == '#')
      continue;
    if (Inputstring == "MeshMode")
    {
      iss >> MeshMode;
      mesh_mode_read = true;
      break;
    }
    else if (Inputstring == "K_Roulette")
      iss >> K_Roulette;
    else if (Inputstring == "K_Splitting")
      iss >> K_Splitting;
    else if (Inputstring == "K_WeightWindow")
      iss >> K_WeightWindow;
    else if (Inputstring == "WWDivertorImportance")
      iss >> WWDivertorImportance;
    else if (Inputstring == "WWHighEnergyEV")
      iss >> WWHighEnergyEV;
    else if (Inputstring == "WWHighEnergyImportance")
      iss >> WWHighEnergyImportance;
    else if (Inputstring == "K_CxCountAtIonization")
      iss >> K_CxCountAtIonization;
    else if (Inputstring == "K_H5Output")
      iss >> K_H5Output;
    else if (Inputstring == "WallH5Level")
      iss >> WallH5Level;
    else if (Inputstring == "WallH5ChunkRows")
      iss >> WallH5ChunkRows;
    else if (Inputstring == "WallHistEnergyBins")
      iss >> WallHistEnergyBins;
    else if (Inputstring == "WallHistEnergyMaxEV")
      iss >> WallHistEnergyMaxEV;
    else if (Inputstring == "WallH5Compression")
      iss >> WallH5Compression;
    else if (Inputstring == "MCMode")
      iss >> MCMode;
    else if (Inputstring == "MCPilotHistories")
      iss >> MCPilotHistories;
    else if (Inputstring == "MCMinHistoriesPerStratum")
      iss >> MCMinHistoriesPerStratum;
    else if (Inputstring == "MCMinPilotNonzero")
      iss >> MCMinPilotNonzero;
    else if (Inputstring == "MCMinProductionNonzero")
      iss >> MCMinProductionNonzero;
    else if (Inputstring == "MCMaxPilotHistories")
      iss >> MCMaxPilotHistories;
    else if (Inputstring == "MCHighEnergyThresholdEV")
      iss >> MCHighEnergyThresholdEV;
    else if (Inputstring == "MCVarianceFloor")
      iss >> MCVarianceFloor;
    else if (Inputstring == "MCObjective")
      iss >> MCObjective;
    else if (Inputstring == "RandomSeed")
      iss >> RandomSeed;
    else if (Inputstring == "OutputMode")
      iss >> OutputMode;
    else if (Inputstring == "HistoryThreads")
      iss >> HistoryThreads;
    else if (Inputstring == "K_NNCs")
      iss >> K_NNCs;
    else if (Inputstring == "NNCollisionModel")
      iss >> NNCollisionModel;
    else if (Inputstring == "K_WSputterDiagnostics")
      iss >> K_WSputterDiagnostics;
    else if (Inputstring == "DCxProductSampling")
      iss >> DCxProductSampling;
    else if (Inputstring == "TrackLengthAuditMode")
      iss >> TrackLengthAuditMode;
    else if (Inputstring == "D2ElasticModel")
      iss >> D2ElasticModel;
    else if (Inputstring == "D2SurfaceTemperature_eV")
      iss >> D2SurfaceTemperatureEV;
    else if (Inputstring == "D2InterfaceEWALL_eV")
      iss >> D2InterfaceEWALLEV;
    else if (Inputstring == "DTargetIncidentModel")
      iss >> DTargetIncidentModel;
    else if (Inputstring == "K_EireneWallSide")
      iss >> K_EireneWallSide;
    else if (Inputstring == "DTargetSheathFactor")
      iss >> DTargetSheathFactor;
    else if (Inputstring == "DTargetIncidentSamples")
      iss >> DTargetIncidentSamples;
    else if (Inputstring == "K_DBoundarySource")
      iss >> K_DBoundarySource;
    else if (Inputstring == "DBoundaryLaunchModel")
      iss >> DBoundaryLaunchModel;
    else if (Inputstring == "numPar_flight_DBoundary")
      iss >> numPar_flight_DBoundary;
    else if (Inputstring == "DBoundaryFluxFile")
      iss >> DBoundaryFluxFile;
    else if (Inputstring == "WallSegmentFile")
      iss >> WallSegmentFile;
    else if (Inputstring == "W_RouletteMin")
      iss >> W_RouletteMin;
    else if (Inputstring == "W_RouletteTarget")
      iss >> W_RouletteTarget;
    else if (Inputstring == "W_SplitMax")
      iss >> W_SplitMax;
    else if (Inputstring == "W_SplitTarget")
      iss >> W_SplitTarget;
    else if (Inputstring == "W_SplitMin")
      iss >> W_SplitMin;
    else if (Inputstring == "MaxSplit")
      iss >> MaxSplit;
    else if (Inputstring == "MaxSplitDepth")
      iss >> MaxSplitDepth;
    else if (Inputstring == "ImportanceOutside")
      iss >> RegionImportance[0];
    else if (Inputstring == "ImportanceDivertor")
      iss >> RegionImportance[1];
    else if (Inputstring == "ImportanceMainChamber")
      iss >> RegionImportance[2];
    else if (Inputstring == "ImportanceMainPoloidalBegin")
      iss >> ImportanceMainPoloidalBegin;
    else if (Inputstring == "ImportanceMainPoloidalEnd")
      iss >> ImportanceMainPoloidalEnd;
    else if (Inputstring == "EireneRateArgumentScale")
    {
      iss >> EireneRateArgumentScale;
      EireneElectronTemperatureScale = EireneRateArgumentScale;
      EireneHeavyEnergyScale = EireneRateArgumentScale;
    }
    else if (Inputstring == "EireneElectronTemperatureScale")
      iss >> EireneElectronTemperatureScale;
    else if (Inputstring == "EireneHeavyEnergyScale")
      iss >> EireneHeavyEnergyScale;
  }
  if (!mesh_mode_read)
    MeshMode = 1;
  if (WideGridMode && (MeshMode != 3 || N_radial != 1))
    throw std::runtime_error("GridType wide requires MeshMode 3 and N_radial 1 (N_poloidal = number of B2 cells)");
  if (CylinderLength > 0. && MeshMode != 3)
    throw std::runtime_error("ToroidalGeometry cylinder needs the triangle mesh (MeshMode 3)");
  if (WideGridMode && K_DBoundarySource)
    throw std::runtime_error("K_DBoundarySource is the classical-grid edge interface; on the wide grid the wall faces recycle as targets");
  if (WideGridMode && K_Pump && !puff_segment_set)
    throw std::runtime_error("A puff on the wide grid needs PuffWallSegment <index in shapedata/wall_segment.txt>");
  if (!std::isfinite(D2SurfaceTemperatureEV) ||
      (D2SurfaceTemperatureEV != -1. && D2SurfaceTemperatureEV <= 0.) ||
      !std::isfinite(D2InterfaceEWALLEV) || D2InterfaceEWALLEV == 0.)
    throw std::runtime_error("Invalid D2 emission energy/temperature setting");
  std::cout << "D2 surface temperature (eV): "
            << (D2SurfaceTemperatureEV > 0. ? D2SurfaceTemperatureEV : T_wall)
            << "; interface EWALL (eV): " << D2InterfaceEWALLEV << std::endl;

  /// Extern Mode
  // std::cout << MeshMode << endl;
  if (MeshMode == 2)
  {
    std::getline(In, line);
    In >> Inputstring >> number_temp;
    Grid3.Set_nx(number_temp);
    // std::cout << Grid3.nx() << endl;
    std::getline(In, line);
    In >> Inputstring >> number_temp;
    Grid3.Set_ny(number_temp);
    // std::cout << Grid3.ny() << endl;
    std::getline(In, line);
    In >> Inputstring >> number_temp;
    Grid3.Set_nCv(number_temp);
    // std::cout << Grid3.nCv() << endl;
    std::getline(In, line);
    In >> Inputstring >> number_temp;
    Grid3.Set_nVx(number_temp);
    // std::cout << Grid3.nVx() << endl;
    std::getline(In, line);
    In >> Inputstring >> number_temp;
    Grid3.Set_nFc(number_temp);
    // std::cout << Grid3.nFc() << endl;
    std::getline(In, line);
    In >> Inputstring >> number_temp;
    Grid3.Set_nCmxVx(number_temp);
    // std::cout << Grid3.nCmxVx() << endl;
  }
  else
  {
    Grid3.Set_nx(0);
    Grid3.Set_ny(0);
    Grid3.Set_nCv(0);
    Grid3.Set_nVx(0);
    Grid3.Set_nFc(0);
    Grid3.Set_nCmxVx(0);
  }

  In.close();

  if (K_H)
  {
    make2D(n_H_1);
    make2D(ua_H_1);
    make2D(Ti_H_thermal);
    make2D(n_H_0);
    make2D(T_H2_0);
    make2D(T_H_0);
    make2D(n_H2_0);
    make2D(n_H2_1);
    make2D(Vi_H);
  }

  if (K_T)
  {
    make2D(n_T_1);
    make2D(ua_T_1);
    make2D(Ti_T_thermal);
    make2D(n_T_0);
    make2D(T_T2_0);
    make2D(T_T_0);
    make2D(n_T2_0);
    make2D(n_T2_1);
    make2D(Vi_T);
  }

  V_1.assign(3, 0.0);
  V_2.assign(3, 0.0);
  if (DCxProductSampling < 0 || DCxProductSampling > 1)
    throw std::invalid_argument("DCxProductSampling must be 0 or 1");
  if (TrackLengthAuditMode < 0 || TrackLengthAuditMode > 1)
    throw std::invalid_argument("TrackLengthAuditMode must be 0 or 1");
  if (DCxProductSampling == 1 && (MeshMode != 3 || K_Maxwell != 1 ||
      K_database != 2 || K_Vi != 1 || K_CX_DT || EireneHeavyEnergyScale != 1.))
    throw std::invalid_argument("Conditional D CX requires mesh3 Maxwell, H.3 rates and standard isotope scaling");
}
