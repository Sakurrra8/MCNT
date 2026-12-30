# Settings File Reference (`setting.log`)

This document is the complete parameter dictionary for MCNT's configuration file, derived directly from `src/Initialize.cpp` and `src/Global.cpp`. Ready-to-edit templates are provided in [`config/setting_classical_template.log`](../config/setting_classical_template.log) and [`config/setting_wide_template.log`](../config/setting_wide_template.log).

---

## Critical Parser Rules (`src/Initialize.cpp`)

Understanding how `Initialize()` parses `setting.log` avoids subtle setup mistakes:

1. **Positional Block (Required, Fixed Order)**:
   - Line 1 is skipped as a comment header.
   - Next lines **must appear in exact sequential order**: `Inputpath`, `Casepath`, `Outputpath`, optional `Databasepath`, `N_poloidal`, `N_radial`, followed by the 47 positional switches and numerical parameters (`K_log` through `coeff_puff`).
   - Every parameter line has the syntax `<KeyName> <Value(s)> [# optional inline comment]`. Inline comments are discarded by `std::getline` after reading the value(s).
2. **Optional Named Block (Order-Independent)**:
   - A second full-file pass parses optional named switches (`GridType`, `MCMode`, `WallH5Level`, `K_DWTrimReflection`, etc.).
   - The sequential pass after `coeff_puff` also scans named options until it encounters `MeshMode`, where it stops (`break`). Therefore, **place `MeshMode 3` at the end of the file** (or, if using `MeshMode 2`, place the 6 extended-mesh dimensions immediately after `MeshMode 2`).
3. **CLI Output Override**:
   - Running `mcnt <settings.log> <output_dir/>` overrides `Outputpath` with `<output_dir/>`.

---

## Part 1: Positional Parameters (Required Order)

### Paths & Grid Dimensions

| Order | Key | Type | Example / CPC Baseline | Description |
|---:|---|---|---|---|
| 1 | `Inputpath` | string | `Inputfile/` | Root input directory (must end with `/`). |
| 2 | `Casepath` | string | `case_input/my_case/` | Case directory (must end with `/`). |
| 3 | `Outputpath` | string | `Outputfile/my_run/` | Output directory (must exist and end with `/`). |
| 4 (opt.) | `Databasepath` | string | `Inputfile/database/` | Optional explicit database path; defaults to `Inputpath + "database/"`. |
| 5 | `N_poloidal` | int | `98` (classical) / `wide_ncv` (wide) | Poloidal grid size including guard cells (`<= NT_POLOIDAL_GRID`). |
| 6 | `N_radial` | int | `38` (classical) / `1` (wide) | Radial grid size including guard cells (`<= NT_RADIAL_GRID`; must be `1` for `GridType wide`). |

### Core Physics & Species Switches

| Order | Key | Type | CPC Baseline | Description |
|---:|---|---:|---:|---|
| 7 | `K_log` | 0/1 | `0` | Dump per-particle trajectory log files (`Xlog`/`Vlog`). Debug only. |
| 8 | `StepLog` | 0/1 | `0` | Verbose per-step logging. Debug only. |
| 9 | `K_H2_elastic` | 0/1 | `1` | Enable molecule-ion elastic collisions (forces `D2ElasticModel=0` if `0`). |
| 10 | `K_EcrossBDrift` | 0/1 | `0` | Enable `E x B` drift for tracked charged intermediates. |
| 11 | `K_Recyc` | 0/1 | `1` | Enable divertor target recycling neutral source. |
| 12 | `K_Rec` | 0/1 | `1` | Enable volumetric plasma recombination source. |
| 13 | `K_Methane` | 0/1 | `0` | Enable `CD4` methane puffing/transport. |
| 14 | `K_C` | 0/1 | `0` | Enable carbon impurity transport. |
| 15 | `K_Ar` | 0/1 | `0` | Enable argon impurity transport. |
| 16 | `K_database` | 1/2 | `2` | Atomic/molecular rate database: `1` = ADAS, `2` = EIRENE (AMJUEL/HYDHEL). |
| 17 | `K_database_Pra` | 1/2 | `2` | Radiative/energy-weighted rate database: `1` = ADAS, `2` = EIRENE H.10/H.8. |
| 18 | `K_Maxwell` | 1/2 | `1` | Velocity sampling: `1` = EIRENE-aligned Maxwellian, `2` = legacy fast Maxwell. |
| 19 | `K_Ei` | 1/2/3 | `2` | Target ion impact energy fallback (`DTargetIncidentModel=0`): `1` = `ei_Dion_{l,r}`, `2` = `2Ti+3Te`, `3` = `Ti`. |
| 20 | `K_WallRefl` | 1/2 | `1` | Wall reflection mode: `1` = TRIM/Eckstein model, `2` = fixed parameters. |
| 21 | `K_backScatter` | 1/2 | `1` | `1` = probabilistic fast reflection vs. thermal re-emission; `2` = legacy deterministic. |
| 22 | `K_MarColl` | 1/2 | `1` | MAR/MAD/MAI channel handling: `1` = separate sub-reactions, `2` = lumped. |
| 23 | `K_flight` | 1/2 | `1` | Tracking algorithm: `1` = mean-free-path flight (required for `MeshMode 3`), `2` = fixed `dt`. |
| 24 | `K_CX_impurity` | 0/1 | `1` | Enable charge-exchange collisions for active impurity species. |
| 25 | `K_Puff` | 5 ints | `0 0 0 0 0` | Five gas-puff port activation flags (`0` = off). |
| 26 | `K_D2Flight` | 0/1 | `0` | `0` = local `D2+` balance (matching EIRENE `NFOL=-1`), `1` = transport `D2+` ions. |
| 27 | `K_abnormal_transport` | 0/1 | `1` | Anomalous radial diffusion for tracked charged test particles. |
| 28 | `K_Reflect` | 1/2/3 | `1` or `2` | Legacy reflection table selector (`1`: built-in Eckstein fit; `2`: 12×7 TRIM `Rn_*/RE_*`; `3`: 25×11 raw TRIM). For pure D-on-W with `K_DWTrimReflection=1`, `K_Reflect=1` avoids needing legacy `Rn_*/RE_*` tables. |
| 29 | `K_ReflectDirection` | 1/2/3 | `3` | Direction model when `K_DWTrimReflection=0`: `1` = cosine, `2` = half-cosine, `3` = specular. |
| 30 | `backGridBoundry` | 0/1 | `1` | Handle particles re-entering plasma grid from vacuum region. |
| 31 | `K_Prob` | 1/2 | `1` | Multi-channel collision combination: `1` = sum rates/cross-sections, `2` = sum probabilities. |
| 32 | `K_H` | 0/1 | `0` | Enable `H`/`H2` transport. |
| 33 | `K_D` | 0/1 | `1` | Enable `D`/`D2` transport. |
| 34 | `K_T` | 0/1 | `0` | Enable `T`/`T2` transport. |
| 35 | `K_back` | 1/2/3 | `2` | Main plasma ion background species: `1` = `H+`, `2` = `D+`, `3` = `T+`. |
| 36 | `K_dn` | 1/2 | `1` | Anomalous diffusivity: `1` = fixed `0.3 m^2/s`, `2` = read `Casepath/dn3da.data`. |
| 37 | `Ratio_T` | double | `0` | Tritium ion density fraction `n_T / n_all`. |
| 38 | `K_CX_DT` | 0/1 | `0` | Enable cross-isotope `D-T` charge exchange. |
| 39 | `K_DT` | 0/1 | `0` | Enable D-T reactor mode. |
| 40 | `K_Wallelement` | 1/2 | `1` | Wall material: `1` = tungsten (`W`), `2` = carbon (`C`). |

### Time-Step, History Budgets & Recycling Coefficients

| Order | Key | Type | CPC Baseline | Description |
|---:|---|---:|---:|---|
| 41 | `dt` | double | `1.e-8` | Time step `[s]` for charged-particle or fixed-`dt` tracking. |
| 42 | `t_max` | double | `10` | Maximum tracking time per history `[s]`. |
| 43 | `numPar_flight` | int | `50000` | Monte Carlo histories for volumetric recombination source. |
| 44 | `numPar_flight_D2` | int | `0` | Histories for `D2` gas puffing. |
| 45 | `numPar_flight_T2` | int | `0` | Histories for `T2` gas puffing. |
| 46 | `numPar_flight_CD4` | int | `0` | Histories for `CD4` gas puffing. |
| 47 | `numPar_flight_Target` | int | `1000000` | Total histories allocated to divertor target recycling strata. |
| 48 | `Num_D2_pump` | double | `0` | `D2` gas puff rate `[s^-1]`. |
| 49 | `Num_T2_pump` | double | `0` | `T2` gas puff rate `[s^-1]`. |
| 50 | `Num_CD4_pump` | double | `0` | `CD4` gas puff rate `[s^-1]`. |
| 51 | `coeff_recyc_target` | double | `1` | Target particle recycling coefficient `[0..1]`. |
| 52 | `coeff_ercyc_wall` | double | `1` | Physical wall particle recycling coefficient `[0..1]`. |
| 53 | `coeff_puff` | double | `0.99` | Recycling coefficient at pumping/puffing surface `[0..1]`. |

---

## Part 2: Optional Named Parameters

### Geometry, Mesh & Surface Mapping

| Key | Default | Valid Values | Description |
|---|---|---|---|
| `MeshMode` | `1` | `1`, `2`, `3` | `1`: structured orthogonal; `2`: extended mesh (expects 6 extra lines `nx, ny, nCv, nVx, nFc, nCmxVx`); **`3`: triangular EIRENE/wide mesh (recommended)**. |
| `GridType` | `classical` | `classical`, `wide` | Grid topology (`wide` requires `WIDE=1` build, `MeshMode 3`, `N_radial 1`, `K_DBoundarySource 0`). |
| `WallSegmentFile` | `shapedata/wall_segment.txt` | relative path | Path relative to `Casepath` for the closed wall polygon. |
| `ToroidalGeometry` | `toroidal` | `toroidal` \| `cylinder <L_m>` | Cell/triangle volume model: `toroidal` (`V = 2*pi*R*A`) or `cylinder <L>` (`V = A * L`, matching EIRENE `NLTRZ`). |
| `K_EireneWallSide` | `1` | `0`, `1`, `2` | `0`: legacy two-sided wall; `1`: EIRENE `ILSIDE=1` strict back-side absorption; `2`: transparent back-side crossing. |
| `WallLabelRecycling` | *(none)* | `<label> <0..1>` | Wide-grid per-label recycling override (repeatable). |
| `WallLabelSurface` | *(none)* | `<label> <ZNML> <0..1>` | Wide-grid per-label EIRENE material code (`ZNML = 100*mass + Z`, e.g., `18474` for W) and recycling coefficient (repeatable). |
| `TrimTables` | *(none)* | `<file1> <file2> ...` | Wide-grid extra TRIM tables inside `Inputpath/database/` for multi-material walls (Lindhard reduced-energy scaling). |
| `PuffWallSegment` | `115` | segment index | Wall segment index in `wall_segment.txt` used for gas puffing (required on wide grids when `K_Pump` is active). |
| `CutPlaneZ` | `NaN` (off) | double `[m]` | Horizontal counting plane `Z = CutPlaneZ` for HFS/LFS flux audit (`cut_plane_flux_*.csv`). |
| `CutPlaneRSplit` | `1.65` | double `[m]` | Radial split coordinate between HFS (`R < CutPlaneRSplit`) and LFS (`R >= CutPlaneRSplit`). |

### Target & Radial Boundary Recycling Sources

| Key | Default | Valid Values | Description |
|---|---|---|---|
| `K_DTargetSourceMode` | `1` | `1`, `2` | `1`: read `profiles_data/recycled_neutral_flux_D_{l,r}.data`; `2`: compute from `n_i * |u_|| * (b.n)| * A_target`. |
| `DTargetIncidentModel` | `1` | `0`, `1`, `2` | `0`: legacy mean energy/angle; **`1`: EIRENE `NEMODS=7` drifting Maxwellian flux + sheath**; `2`: normal monoenergetic sensitivity. |
| `DTargetSheathFactor` | `-1.0` | double | `<= 0`: dynamic EIRENE sheath potential from local `D+` flow; `> 0`: fixed `Te` multiplier. |
| `DTargetIncidentSamples` | `4096` | int (`>= 256`) | Quasi-random Halton samples per target cell for incident energy/angle/reflection averaging. |
| `K_DBoundarySource` | `0` | `0`, `1` | `1`: enable EIRENE-like radial boundary strata (PFRSide1, PFRSide2, OuterSide) from `FNIY` (`classical` mode only). |
| `DBoundaryLaunchModel` | `0` | `0`, `1` | `0`: EIRENE surface recycling (fast D + thermal D2); `1`: direct outward neutral sensitivity. |
| `numPar_flight_DBoundary` | `6000` | int (`>= 0`) | Total histories allocated to radial boundary strata (`500000` in CPC baseline). |
| `DBoundaryFluxFile` | `2D_data/fnay_Dplus.dat` | path | Path (relative to `Casepath` or absolute) to `FNIY` file. |

### Surface Reflection & Collision Physics

| Key | Default | Valid Values | Description |
|---|---|---|---|
| `K_DWTrimReflection` | `0` | `0`, `1` | `1`: load 84-block 3D TRIM quantile table (`DWTrimDatabase`) for D-on-W energy, polar, and azimuthal reflection sampling. |
| `DWTrimDatabase` | `D_on_W` | filename | Filename inside `Inputpath/database/`. |
| `K_DWTargetActualAngle` | `1` | `0`, `1` | Used in `DTargetIncidentModel=0`: `0` = fixed `60 deg`, `1` = local `B`-to-target-normal angle. |
| `SurfaceTemperature_eV` | `0.1` | double `> 0` | Physical wall thermal re-emission temperature `T_wall [eV]`. |
| `D2SurfaceTemperature_eV` | `-1.0` | `-1` or `> 0` | `-1`: inherit `SurfaceTemperature_eV`; `> 0`: override thermal temperature for `D2` re-emission only `[eV]`. |
| `D2InterfaceEWALL_eV` | `-0.0388` | non-zero double | Interface `D2` launch energy: negative = Maxwellian-flux temperature `|E|` `[eV]`; positive = monoenergetic `[eV]`. |
| `DWTrimERMIN_eV` | `0.0` | double `>= 0` | Disable fast TRIM reflection below this incident energy `[eV]` (EIRENE `ERMIN`, `1.0 eV` in baseline). |
| `D2ElasticModel` | `2` | `0`, `1`, `2`, `3` | `0`: off; `1`: H.3 moment; `2`: EIRENE default; **`3`: H.0/H.1/H.3 `sigma*v`-conditioned ion sampling**. |
| `DCxProductSampling` | `0` | `0`, `1` | `0`: drifting Maxwellian background ion; `1`: HYDHEL H.1 `sigma(g)*g` rejection sampling (requires `MeshMode 3`, `K_Maxwell 1`, `K_database 2`). |
| `K_NNCs` | `0` | `0`, `1` | Enable neutral-neutral collisions (`0` in CPC paper baseline). |
| `NNCollisionModel` | `0` | `0`, `1` | `0`: binary elastic with sampled partner; `1`: EIRENE BGK model. |
| `EireneRateArgumentScale` | `1.0` | double | Optional sensitivity multiplier for both `EireneElectronTemperatureScale` and `EireneHeavyEnergyScale`. |
| `EireneElectronTemperatureScale` | `1.0` | double | Sensitivity multiplier for electron-impact rate argument. |
| `EireneHeavyEnergyScale` | `1.0` | double | Sensitivity multiplier for heavy-particle rate argument. |

### Stratified Sampling, Variance Reduction & Diagnostics

| Key | Default | Valid Values | Description |
|---|---|---|---|
| `MCMode` | `0` | `0`, `1`, `2` | `0`: ordinary proportional MC; **`1`: adaptive pilot + Neyman-optimal production allocation**; `2`: fixed EIRENE-like strata. |
| `MCObjective` | `W_sputter_physical_wall` | `W_sputter_physical_wall`, `physical_wall_flux`, `total_surface_flux` | Target quantity of interest (QoI) for pilot optimization and `D_W_qoi_summary.csv`. |
| `MCPilotHistories` | `2000` | int `>= 0` | Initial pilot history budget across active D/D2 strata (`MCMode=1`). |
| `MCMinHistoriesPerStratum` | `100` | int `>= 0` | Minimum production histories per active stratum (`100000` in CPC baseline). |
| `MCMinPilotNonzero` | `5` | int `>= 0` | Minimum nonzero QoI pilot histories per stratum before locking allocation. |
| `MCMinProductionNonzero` | `5` | int `>= 1` (for W sputter) | Minimum nonzero QoI histories for `"resolved"` uncertainty status. |
| `MCMaxPilotHistories` | `100000` | int | Hard upper bound on adaptive pilot expansion. |
| `MCHighEnergyThresholdEV` | `216.0` | double `>= 0` | Diagnostic threshold `[eV]` for high-energy CX tracking (`220` in CPC paper; W sputtering always uses the full yield table). |
| `MCVarianceFloor` | `1.e-6` | double `>= 0` | Minimum per-stratum response `sigma` floor in Neyman allocation. |
| `K_WSputterDiagnostics` | `1` | `0`, `1` | Load `Databasepath/D_W_sputtered.data` and tally tungsten sputtering (required for `W_sputter_physical_wall`). |
| `RandomSeed` | `123456789` | uint64 | Global 64-bit random number generator seed. |
| `HistoryThreads` | `1` | int `>= 1` | Keep `1` for deterministic serial history tracking. |
| `K_TrackLengthSources` | `0` | `0`, `1` | `1`: additionally tally reaction rates with track-length estimators (`SnTL_*`). |
| `TrackLengthAuditMode` | `0` | `0`, `1` | `1`: write `track_length_estimator_audit_{D,D2}.csv`. |
| `K_CxCountAtIonization` | `0` | `0`, `1` | `1`: write `D_cx_count_at_ionization.csv` histogram. |
| `K_Roulette` | `0` | `0`, `1` | Enable Russian roulette (`W_RouletteMin`, `W_RouletteTarget`). |
| `K_Splitting` | `0` | `0`, `1` | Enable regional importance splitting (`W_SplitMax`, `W_SplitTarget`, `W_SplitMin`, `MaxSplit`, `MaxSplitDepth`, `ImportanceOutside`, `ImportanceDivertor`, `ImportanceMainChamber`, `ImportanceMainPoloidalBegin`, `ImportanceMainPoloidalEnd`). |
| `K_WeightWindow` | `0` | `0`, `1` | Enable region/energy weight window (`WWDivertorImportance`, `WWHighEnergyEV`, `WWHighEnergyImportance`). |

### Output Control

| Key | Default | Valid Values | Description |
|---|---|---|---|
| `OutputMode` | `diagnostic` | `wall_only`, `benchmark_core`, `diagnostic`, `legacy_full` | Controls which field/diagnostic files are written (see [`OUTPUT_SCHEMA.md`](OUTPUT_SCHEMA.md)). |
| `WallH5Level` | `1` | `0`, `1`, `2` | HDF5 detail level in `D_W_stats.h5`: `0` = Minimal, `1` = Diagnostic, `2` = Full (+ per-event table). |
| `WallHistEnergyBins` | `200` | int | Uniform energy bins in `[0, WallHistEnergyMaxEV]` (`1600` in CPC baseline). |
| `WallHistEnergyMaxEV` | `1500.0` | double | Upper energy bound `[eV]` of wall-impact histograms (`8000` in CPC baseline; impacts above max pile into last bin). |
| `WallH5ChunkRows` | `65536` | int | HDF5 chunk row size for compressed 1D datasets. |
| `WallH5Compression` | `4` | `0..9` | HDF5 gzip deflate level. |
| `K_H5Output` | `1` | `0`, `1` | Legacy compatibility flag (superseded by `OutputMode`). |
