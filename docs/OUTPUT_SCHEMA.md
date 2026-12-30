# Output Schema & Diagnostic Modes

All simulation outputs are written into `Outputpath` (which must exist before launching `mcnt`).

---

## 1. Output Modes (`OutputMode`)

| `OutputMode` | Intended Use | Key Files Written |
|---|---|---|
| `wall_only` | Fast production runs focused on wall impact, W sputtering, and deuterium particle conservation | `D_W_stats.h5`, `D_W_qoi_summary.csv`, `source_stratum_summary.csv`, `D_target_mc_allocation.csv` (if `MCMode=1`), `Sn_*_Tri`, `D2p_balance_*.csv`, `*_transport_loss_summary.csv`, `runtime_report.txt`, `variance_reduction_report.txt` |
| `benchmark_core` | Lean D/D2 transport benchmark against EIRENE (classical or wide grid) | `D_W_stats.h5`, `wall_flux_qoi_summary.csv`, 2D & Tri `n`, `T`, `Sn_CX`, `surface_reemission_*.csv`, `wall_side_impact_*.csv`, `cut_plane_flux_*.csv`, `D_boundary_source.csv`, wide-grid stratum CSVs (if `GridType wide`), `benchmark_core_manifest.txt` |
| `diagnostic` *(CPC paper baseline)* | Full neutral fields, wall impact & sputtering diagnostics, source/surface audits | Everything in `wall_only` + full 2D/Tri density, temperature, energy, momentum, ionization/CX/recombination/MAR source fields, `D_W_stats.h5`, `D_W_qoi_summary.csv`, `recycling_D.txt`, `surface_reemission_*.csv`, `wall_side_impact_*.csv`, `target_impact_*.csv`, `D_boundary_source.csv`, `Bx`/`By`/`Bz` |
| `legacy_full` | Backward-compatible full ASCII dump including additional legacy velocity/histogram dumps | Everything in `diagnostic` plus legacy full ASCII diagnostic arrays |

Common metadata written on every full run:
- `runtime_report.txt`: Stage wall-clock timings (`Initialize`, `Read`, `Prepare`, `Transport`, `OutputIO`, `Total`).
- `variance_reduction_report.txt`: Roulette/splitting configuration and event counts.
- `D_CX_sampling_model.txt`: Records active `DCxProductSampling` mode.
- `D_target_mc_allocation.csv`: Pilot & production history allocation per stratum (when `MCMode = 1`).
- `D_W_qoi_summary.csv` (or `wall_flux_qoi_summary.csv` in `benchmark_core`): Per-stratum and total unbiased QoI estimate, sample variance, standard error, 95% confidence interval (`ci95_low`, `ci95_high`), nonzero history count, and `resolved` / `under_resolved` status.

---

## 2. HDF5 Wall-Impact & Sputtering File (`D_W_stats.h5`, group `/D_W`)

Written by `WallImpactTracker::writeH5()` (`src/WallImpactTracker.cpp`, `schema_version = 8`). All 1D/2D datasets use chunked gzip compression (`WallH5ChunkRows`, `WallH5Compression`).

### 2.1 Group `/D_W` Attributes
- Dimensions & bins: `NWALL` (`physical_wall_count + target_count`), `physical_wall_count`, `target_count`, `NBIN_E`, `NBIN_MU`, `E_min`, `E_max`, `mu_min`, `mu_max`, `energy_overflow_in_last_bin` (`1`).
- Run provenance: `schema_version`, `output_level` (`WallH5Level`), `mc_objective`, `mc_objective_name`, `high_energy_threshold_eV`, `minimum_nonzero_histories`, `random_seed`, `setting_file`, `code_version`, `output_mode`, `yield_out_of_range_policy`, `history_count`.

### 2.2 Always Written (`WallH5Level >= 0`: `Minimal`, `Diagnostic`, `Full`)
- `/D_W/surface_metadata/`: Per-segment geometry (`wall_id`, `surface_type` where `11 = physical_wall` and `1 = target`, `surface_index`, `area_m2`, `midpoint_r_m`, `midpoint_z_m`, `normal_r`, `normal_z`, `poloidal_s_m`).
- `/D_W/flux3d/`: Sparse 3D impact flux tally (`wall`, `energy_bin`, `mu_bin`, `sum` in `s^-1`).
- `/D_W/totalFlux`: 1D array `[NWALL]` of total incident particle flux (`s^-1`) per surface segment.
- `/D_W/totalSputter`: 1D array `[NWALL]` of total sputtered W atom rate (`s^-1`) per surface segment (when `K_WSputterDiagnostics = 1`).
- `/D_W/energyHist`, `/D_W/angleHist`, `/D_W/sputterEnergyHist`, `/D_W/sputterAngleHist`: 2D arrays `[NWALL, NBIN_E]` and `[NWALL, NBIN_MU]`.
- `/D_W/yield_E_grid`, `/D_W/yield_A_grid`: Loaded sputtering yield table axes.
- `/D_W/qoi/`: Stratum-resolved QoI moments (`sampling_stratum`, `primary_source`, `primary_species`, `history_count`, `nonzero_history_count`, `under_resolved`, `sum`, `sum_sq`, `sample_variance`, `variance_of_sum`, `standard_error`, `ci95_low`, `ci95_high`).

### 2.3 Added at `WallH5Level >= 1` (`Diagnostic` and `Full`)
- `/D_W/by_primary_source/` & `/D_W/by_last_cx_source/`: Sparse `(source, wall, energy_bin, mu_bin, sum)` flux tallies decomposing wall impacts by **primary launch source** and **last-CX birth source**.
- `/D_W/history/`: Unbiased per-history sparse variance & cross-bin covariance estimators:
  - `sparse_scores/`, `wall`, `energy_bin`, `mu_bin`, `sum`, `sum_sq`, `variance`, `variance_of_sum`
  - `by_sampling_stratum/` and `by_sampling_stratum/cross/` (stratum-resolved bin variances and covariances)
  - `cross/` (total cross-bin covariances)
- `/D_W/history_score_by_sampling_stratum/`: Per-stratum pilot/production history score moments.

### 2.4 Added at `WallH5Level == 2` (`Full` — CPC Paper Mainline)
- `/D_W/events/`: Per-impact event table recording full particle-history lineage for every physical-wall/target hit (`wall_id`, `surface_type`, `surface_index`, `energy_eV`, `mu`, `weight`, `primary_source`, `primary_species`, `last_cx_source`, `has_last_cx`, `last_cx_triangle`, `last_cx_b2_i`, `last_cx_b2_j`, `last_cx_r`, `last_cx_z`, `last_cx_energy_before_eV`, `last_cx_energy_after_eV`, `last_cx_local_ni_m3`, `last_cx_local_Ti_eV`, `path_length_from_last_cx_m`, `ionization_optical_depth_from_last_cx`, `surface_interactions_since_last_cx`, `charged_intermediate_since_last_cx`, `neutral_neutral_collisions_since_last_cx`, `cx_count`, `history_id`).

> **Storage Tip**: `WallH5Level 2` writes the full event list and can produce large `.h5` files (tens to hundreds of MB for 1.5M+ histories). Use `WallH5Level 1` when only marginal spectra, source decompositions, and variance/CI summaries are needed.

---

## 3. Specialized CLI Diagnostic Modes

1. **`--self-test-last-cx-lineage`** (no case files needed):
   - Runs `Particle::RunLastCxLineageRegression()` to verify internal lineage state transitions. Exits `0` on pass.
2. **`--target-source-only <settings.log> <new_output_dir> <samples_per_stratum>`**:
   - Creates `<new_output_dir>` (must NOT already exist), runs `Initialize -> Read -> Prepare`, resamples initial divertor target `D`/`D2` launch spectra, and outputs `target_incident_D.csv`, `target_launch_{D,D2}.csv`, `target_launch_spectrum_{D,D2}.csv`, and `target_source_only_manifest.txt`.
3. **`--source-first-event` / `--source-cx-probe` / `--source-cx-paired`**:
   - Tracks only the first flight of sampled primary D atoms (`source_first_events_D.csv`, `source_first_event_inventory.csv`, and optionally `cx_first_fate_probe.csv` or `cx_sampling_pair.csv` + `cx_h1_coefficients.csv` / `cx_h1_cross_section.csv`).
