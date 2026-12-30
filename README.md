# MCNT — Monte Carlo Neutral Transport Code

[![Language](https://img.shields.io/badge/C%2B%2B-17-blue.svg)](https://isocpp.org/)
[![OpenMP](https://img.shields.io/badge/OpenMP-supported-green.svg)](https://www.openmp.org/)
[![HDF5](https://img.shields.io/badge/HDF5-C%2B%2B%20API-orange.svg)](https://www.hdfgroup.org/)
[![License](https://img.shields.io/badge/License-MIT-lightgrey.svg)](LICENSE)

> **中文简介请见 [README_ZH.md](README_ZH.md)。**

**MCNT** is a 2D-space / 3D-velocity kinetic Monte Carlo neutral particle transport solver for magnetic confinement fusion edge plasmas (tokamak scrape-off layer, divertor, and main-chamber vacuum region), developed by **Yu Bian** at the **PSI&APD Research Group, School of Physics, Dalian University of Technology** (Plasma-Surface Interactions & Atmospheric Pressure Discharge Research Group). It tracks neutral atoms and molecules (`D`, `D2`, as well as optional `H/H2`, `T/T2`, and impurity species) on unstructured triangular meshes coupled to 2D SOLPS-ITER plasma backgrounds (both classical structured B2 grids and SOLPS-ITER wide grids).

This release extends the foundational MCNT code ([Bian et al., *Contrib. Plasma Phys.* **64** (2024) e202300148](https://doi.org/10.1002/ctpp.202300148)) with unstructured triangular meshes extending to the first wall, mean-free-path optical-depth tracking, and a **particle-history-based wall-erosion diagnostic framework** for studying charge-exchange (CX) neutral physical sputtering of tokamak first walls:

- **Full-history lineage & generation tracking**: Tracks each primary history from recycling or volumetric birth through multi-generation CX cascades, molecular dissociation, surface fast reflection, and thermal re-emission.
- **Bivariate wall-impact and sputtering tallies**: Records energy- and incidence-angle-resolved (`E`, `mu = cos(theta)`) impact fluxes and tungsten physical sputtering yields per physical wall segment and divertor target face in compressed HDF5 (`D_W_stats.h5`) and CSV summaries.
- **Stratum-resolved uncertainty quantification & adaptive Neyman allocation**: Computes unbiased per-history variance/covariance estimators across source strata (inner/outer targets, radial PFR/outer-SOL boundaries, volumetric recombination) with rare-event pilot expansion (`MCMode = 1`).
- **EIRENE-aligned physics options**: Supports AMJUEL/HYDHEL polynomial reaction rates, 84-block 3D TRIM reflection quantile sampling (`D_on_W`), EIRENE `NEMODS=7` target sheath-accelerated ion recycling and `NEMODS=6` radial-boundary (`FNIY`) recycling, and optional variance reduction (Russian roulette, regional splitting, weight windows).

> **Note on Case Data & Third-Party Databases**
> This repository distributes **source code, build files, configuration templates, and full schema specifications only**. No device-specific plasma backgrounds (`case_input/`) or third-party atomic/PMI data tables (`Inputfile/database/`) are bundled. Every required input file, column format, unit, and database source is documented in [`docs/`](docs/) so users can build and run their own cases cleanly.

---

## Repository Layout

```text
MCNT/
├── include/                          # C++17 headers (18 files)
├── src/                              # C++17 solver implementation (22 files)
├── config/
│   ├── setting_classical_template.log  # Annotated settings template (classical B2 + fort.33/34/35)
│   └── setting_wide_template.log       # Annotated settings template (SOLPS-ITER wide grid)
├── case_input/                       # Place user cases here (see docs/CASE_SETUP_GUIDE.md)
├── Inputfile/database/               # Place external atomic/PMI tables here (see docs/DATABASE_SETUP.md)
├── docs/
│   ├── CASE_SETUP_GUIDE.md           # Exact file tree, headers, units, & indexing for building a case
│   ├── SETTINGS_REFERENCE.md         # Full dictionary of setting.log keys, defaults, & parser rules
│   ├── DATABASE_SETUP.md             # Obtaining & formatting AMJUEL, HYDHEL, TRIM, & sputtering tables
│   └── OUTPUT_SCHEMA.md              # Output modes, HDF5 (/D_W) datasets, CSV tables, & CLI tools
├── Makefile                          # Portable GNU Make build (standard & WIDE=1 builds)
├── CMakeLists.txt                    # Portable CMake (>= 3.16) build
├── CITATION.cff                      # Software citation metadata
└── LICENSE                           # License file
```

---

## Dependencies & Building

### Prerequisites
- C++17 compiler (tested with GCC / `g++` >= 9 on Linux / WSL2 Ubuntu)
- OpenMP runtime (`libgomp`)
- HDF5 library with **C++ bindings** (`H5Cpp.h`, `libhdf5_cpp`, `libhdf5`)
- GNU Make (`make`) or CMake (`>= 3.16`)

On Ubuntu / Debian (including WSL2):

```bash
sudo apt update
sudo apt install build-essential libhdf5-dev pkg-config
```

### Build with GNU Make

```bash
# 1. Standard build (classical B2 grid, compile-time capacity 98 x 38, max 80 targets)
make -j4

# 2. Custom classical grid capacity (if your B2 grid exceeds 98 x 38)
make -j4 NT_POLOIDAL_GRID=128 NT_RADIAL_GRID=48 NT_MAX_TARGETS=120

# 3. Wide-grid build (flattened B2 cells, capacity 20000 x 1, max 2000 recycling faces)
make WIDE=1 -j4

# 4. Explicit HDF5 installation prefix (e.g., HPC clusters)
make -j4 HDF5_DIR=/path/to/hdf5
```

Executables are written to `bin/mcnt` (standard) or `bin/mcnt_wide` (`WIDE=1`).

### Build with CMake

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4
# For wide-grid capacity:
cmake -S . -B build_wide -DCMAKE_BUILD_TYPE=Release -DMCNT_WIDE_GRID=ON
cmake --build build_wide -j4
```

### Quick Smoke Check (No Case Data Required)

```bash
./bin/mcnt --version
./bin/mcnt --self-test-last-cx-lineage
```

---

## Preparing & Running a Case

Because this clean release ships without bundled cases or third-party databases, follow these four steps to build and run a simulation:

1. **Populate external databases** in `Inputfile/database/` (or export `NT_DATABASE_PATH=/path/to/database/`):
   - Required for D/D2 on tungsten (`K_database 2`, `K_DWTrimReflection 1`, `K_WSputterDiagnostics 1`, `K_Reflect 1`):
     `amjuel.txt`, `hydhel.txt`, `D_on_W`, and `D_W_sputtered.data`.
   - Full instructions and file formats: **[`docs/DATABASE_SETUP.md`](docs/DATABASE_SETUP.md)**.
2. **Prepare a case directory** (e.g., `case_input/my_case/`) containing the plasma geometry, triangular mesh, 2D SOLPS plasma fields, and target/boundary fluxes:
   - Complete file-by-file specification (classical & wide-grid): **[`docs/CASE_SETUP_GUIDE.md`](docs/CASE_SETUP_GUIDE.md)**.
3. **Create a settings file** by copying `config/setting_classical_template.log` (or `config/setting_wide_template.log`) and editing `Casepath`, `Outputpath`, `N_poloidal`, and `N_radial`:
   - Complete parameter reference and parser rules: **[`docs/SETTINGS_REFERENCE.md`](docs/SETTINGS_REFERENCE.md)**.
4. **Create the output directory and run**:

```bash
mkdir -p Outputfile/my_run
export NT_DATABASE_PATH="$(pwd)/Inputfile/database"
OMP_NUM_THREADS=1 ./bin/mcnt config/my_case_setting.log Outputfile/my_run/
```

> **Important**: Create the target output directory (`Outputfile/my_run/`) beforehand and include a trailing `/` on directory paths (`Inputpath`, `Casepath`, `Outputpath`, `Databasepath`). When passing a 2nd CLI argument (`Outputfile/my_run/`), it overrides `Outputpath` inside the settings file.

---

## Command-Line Interface

| Command | Description |
|---|---|
| `mcnt <settings.log> [output_dir/]` | Run full MCNT neutral transport simulation (`Initialize` -> `Read` -> `Prepare` -> `Moncar` -> `Output`). |
| `mcnt --version` | Print embedded Git commit / release version string. |
| `mcnt --self-test-last-cx-lineage` | Run built-in unit regression test for last-CX lineage tracking (no input files required). |
| `mcnt --target-source-only <settings.log> <new_out_dir> <N>` | Resample divertor target `D`/`D2` launch spectra (`N` samples/stratum) without running transport. |
| `mcnt --source-first-event <settings.log> <new_out_dir> <N>` | Sample initial D flights and record first-event outcomes (CX, ionization, wall/target/core escape). |
| `mcnt --source-cx-probe <settings.log> <new_out_dir> <N>` | Same as `--source-first-event`, plus `cx_first_fate_probe.csv` for post-CX flight fates. |
| `mcnt --source-cx-paired <settings.log> <new_out_dir> <N> <replicates> <seed>` | Paired comparison of Maxwellian vs. `sigma(g)*g` rejection CX sampling (`cx_sampling_pair.csv`). |

See [`docs/OUTPUT_SCHEMA.md`](docs/OUTPUT_SCHEMA.md) for full descriptions of all HDF5 and CSV outputs.

---

## Citation

If you use MCNT in published work, please cite the foundational MCNT methodology paper (also encoded in [`CITATION.cff`](CITATION.cff)):

> Y. Bian, Y. Wang, C. Sang, Y. Wu, M. Zhang, and Y. Wang, *Development of Monte Carlo neutral transport code and the application to methane seeding plasma detachment*, Contributions to Plasma Physics **64** (7–8), e202300148 (2024). DOI: [10.1002/ctpp.202300148](https://doi.org/10.1002/ctpp.202300148)

```bibtex
@article{Bian2024MCNT,
  author  = {Bian, Yu and Wang, Yilin and Sang, Chaofeng and Wu, Yihan and Zhang, Mingzhou and Wang, Yue},
  title   = {Development of Monte Carlo neutral transport code and the application to methane seeding plasma detachment},
  journal = {Contributions to Plasma Physics},
  volume  = {64},
  number  = {7--8},
  pages   = {e202300148},
  year    = {2024},
  doi     = {10.1002/ctpp.202300148}
}
```

## Author & Affiliation

- **Author**: Yu Bian
- **Group**: PSI&APD Research Group (Plasma-Surface Interactions & Atmospheric Pressure Discharge Research Group), School of Physics, Dalian University of Technology (大连理工大学物理学院 PSI&APD 研究团队)

---

## License

This software is released under the MIT License — see [`LICENSE`](LICENSE). Third-party atomic and surface databases (EIRENE AMJUEL/HYDHEL, TRIM, SDTrimSP, Open-ADAS) remain governed by their respective upstream licenses and are not redistributed in this repository.
