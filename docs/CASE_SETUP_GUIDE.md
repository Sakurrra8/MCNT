# Case Setup Guide (`case_input/<case_name>/`)

This guide specifies **every file** MCNT reads from `Casepath` (as set in `setting.log`), including exact relative paths, header requirements, column layouts, units, coordinate conventions, and guard-cell indexing. No actual tokamak case data is bundled in this repository; use this specification to construct or export your own cases from SOLPS-ITER or synthetic plasma backgrounds.

MCNT supports two primary `MeshMode 3` (triangular mesh) topologies:
1. **[Mode A: Classical Structured B2 + EIRENE Triangular Mesh](#mode-a-classical-structured-b2--eirene-triangular-mesh-gridtype-classical)** (default; used for the CPC paper EAST study).
2. **[Mode B: SOLPS-ITER Wide-Grid Mode](#mode-b-solps-iter-wide-grid-mode-gridtype-wide-requires-make-wide1)** (unstructured flattened B2 cells; compiled with `WIDE=1`).

> **Path Convention**: `Casepath` in `setting.log` **must end with a trailing slash** `/` (e.g., `case_input/my_case/`), because MCNT concatenates `Casepath + "2D_data/..."`.

---

## Mode A: Classical Structured B2 + EIRENE Triangular Mesh (`GridType classical`)

### 1. Required Directory Structure

```text
case_input/<case_name>/
├── shapedata/
│   ├── wall_segment.txt               # [Required] Closed physical wall polygon (m, clockwise)
│   ├── com_nx1                        # [Required] B2 cell corner 0 R-coordinates (m)
│   ├── com_nx2                        # [Required] B2 cell corner 1 R-coordinates (m)
│   ├── com_nx3                        # [Required] B2 cell corner 2 R-coordinates (m)
│   ├── com_nx4                        # [Required] B2 cell corner 3 R-coordinates (m)
│   ├── com_ny1                        # [Required] B2 cell corner 0 Z-coordinates (m)
│   ├── com_ny2                        # [Required] B2 cell corner 1 Z-coordinates (m)
│   ├── com_ny3                        # [Required] B2 cell corner 2 Z-coordinates (m)
│   └── com_ny4                        # [Required] B2 cell corner 3 Z-coordinates (m)
├── solps_output/
│   ├── fort.33                        # [Required] EIRENE triangle vertex coordinates (cm!)
│   ├── fort.34                        # [Required] EIRENE triangle vertex indices (1-based)
│   └── fort.35                        # [Required] EIRENE triangle neighbors & B2 cell map
├── 2D_data/
│   ├── vol_2D.dat                     # [Required] B2 cell volume (m^3)
│   ├── ne_2D.dat                      # [Required] Electron density n_e (m^-3)
│   ├── te_2D.dat                      # [Required] Electron temperature T_e (eV)
│   ├── ti_2D.dat                      # [Required] Ion temperature T_i (eV)
│   ├── ua_Dion_2D.dat                 # [Required] D+ parallel velocity u_|| (m/s)
│   ├── nDion_2D.data                  # [Required] D+ density (m^-3)
│   ├── nDatom_2D.data                 # [Required] Background D0 density (m^-3)
│   ├── tDatom_2D.data                 # [Required] Background D0 temperature (eV)
│   ├── nDmolecule_2D.data             # [Required] Background D2 density (m^-3)
│   ├── tDmolecule_2D.data             # [Required] Background D2 temperature (eV)
│   ├── nDmoleculeion_2D.data          # [Required] Background D2+ density (m^-3)
│   ├── bb_2D.dat                      # [Required] Total magnetic field |B| (T)
│   ├── bpol_2D.dat                    # [Required] Poloidal magnetic field B_pol (T)
│   ├── brad_2D.dat                    # [Required] Radial magnetic field B_rad (T)
│   ├── btor_2D.dat                    # [Required] Toroidal magnetic field B_tor (T)
│   ├── Ep_2D.dat                      # [Required] Poloidal electric field E_pol (V/m)
│   ├── Er_2D.dat                      # [Required] Radial electric field E_rad (V/m)
│   ├── fnay_Dplus.dat                 # [Conditional: K_DBoundarySource=1] Radial D+ flux (s^-1)
│   ├── ei_Dion_l.data                 # [Conditional: K_Ei=1] Inner target ion energy flux
│   ├── ei_Dion_r.data                 # [Conditional: K_Ei=1] Outer target ion energy flux
│   └── nT*_2D.data / tT*_2D.data / ua_Tion_2D.dat  # [Conditional: K_T=1] Tritium fields
├── profiles_data/
│   ├── recycled_neutral_flux_D_l.data # [Required if K_D=1] Inner target recycled D flux (s^-1)
│   ├── recycled_neutral_flux_D_r.data # [Required if K_D=1] Outer target recycled D flux (s^-1)
│   ├── recycled_neutral_flux_T_l.data # [Conditional: K_T=1] Inner target recycled T flux (s^-1)
│   └── recycled_neutral_flux_T_r.data # [Conditional: K_T=1] Outer target recycled T flux (s^-1)
├── D_0_n_Tri                          # [Required] Per-triangle background D0 density (m^-3)
├── D2_0_n_Tri                         # [Required] Per-triangle background D2 density (m^-3)
├── D_0_T_Tri                          # [Required] Per-triangle background D0 temperature (eV)
├── D2_0_T_Tri                         # [Required] Per-triangle background D2 temperature (eV)
├── D_0_V_Tri                          # [Required] Per-triangle background D0 velocity (m/s)
├── D2_0_V_Tri                         # [Required] Per-triangle background D2 velocity (m/s)
└── dn3da.data                         # [Conditional: K_dn=2] Radial anomalous diffusion profile
```

---

### 2. Detailed File Format Specifications (Mode A)

#### 2.1 Physical Wall Polygon (`shapedata/wall_segment.txt`, or custom `WallSegmentFile`)
- **Parsed by**: `GRID::ReadWall()` and `eirene::WALL::Wallread()` in `src/Grid.cpp`.
- **Units**: Meters `[m]` (`R`, `Z`).
- **Orientation**: **Clockwise** closed poloidal polygon (with `K_EireneWallSide = 1`, the inward plasma-facing normal is computed assuming clockwise vertex ordering).
- **Format**:
  - Line 1: Integer `N_pts = N_segments + 1` (number of vertices including closing point; the parser sets `Wall_num_ = N_pts - 1`, reads `Wall_num_` coordinate pairs, and automatically closes segment `Wall_num_ - 1` back to vertex `0`).
  - Lines `2 .. N_pts`: Two whitespace-separated floating-point numbers `R_m  Z_m`.

```text
5
1.350  -0.950
1.350   0.950
2.350   0.950
2.350  -0.950
1.350  -0.950
```

#### 2.2 Structured B2 Cell Corners (`shapedata/com_nx1..4`, `com_ny1..4`)
- **Parsed by**: `GridRead()` (`src/Read.cpp`) and `GRID::PointRead()` (`src/Grid.cpp`).
- **Units**: Meters `[m]`.
- **Grid Size**: `N_poloidal x N_radial` **including 2 guard cells in each direction** (e.g., a standard 96×36 physical SOLPS B2 grid has `N_poloidal = 98`, `N_radial = 38`, with `i = 0, N_poloidal-1` and `j = 0, N_radial-1` as guard cells).
- **Compile-Time Check**: `N_poloidal <= NT_POLOIDAL_GRID` and `N_radial <= NT_RADIAL_GRID` (defaults `98 x 38`; override at compile time if your grid is larger).
- **Format**: Plain whitespace-separated numbers, **no header line**, containing `N_poloidal * N_radial` values read in row-major loop order (`for i = 0..N_poloidal-1`, `for j = 0..N_radial-1`).
  - `com_nx1..4`: `R` coordinates of quadrilateral corners `0, 1, 2, 3` (lower-left, lower-right, upper-right, upper-left matching SOLPS `crx`).
  - `com_ny1..4`: `Z` coordinates of corners `0, 1, 2, 3` (matching SOLPS `cry`).

> **Note on Classical Single-Null X-Point Indexing**: In `GRID::GRID_Read()` (`src/Grid.cpp`) and `DBoundarySourceModel::Prepare()` (`src/DBoundarySource.cpp`), the classical structured plasma/core boundary logic assumes the standard 96-poloidal single-null cut positions (`i = 1..24` inner PFR, `i = 25..72` core boundary, `i = 73..N_poloidal-2` outer PFR). If your device uses a different poloidal cut layout, either adjust those index bounds in `src/Grid.cpp` / `src/DBoundarySource.cpp` or use **Wide-Grid Mode (`GridType wide`)**, which reads arbitrary topology directly from `wide/`.

#### 2.3 EIRENE Unstructured Triangular Mesh (`solps_output/fort.33`, `fort.34`, `fort.35`)
- **Parsed by**: `TriMesh::read_fort33()`, `read_fort34()`, `read_fort35()` in `src/Grid.cpp`.
- **Standard SOLPS-ITER / EIRENE ASCII files**:
  - **`fort.33`** (node coordinates):
    - First integer: `num_Nodes`.
    - Next `num_Nodes` floats: all node `R` coordinates in **centimeters `[cm]`**.
    - Next `num_Nodes` floats: all node `Z` coordinates in **centimeters `[cm]`**.
    - *Important*: `read_fort33()` divides all coordinates by `100.0` to convert from `cm` to `m`.
  - **`fort.34`** (triangle vertices):
    - First integer: `num_tris`.
    - Next `num_tris` rows: `tri_id  v1  v2  v3` (1-based node indices; converted to 0-based internally).
  - **`fort.35`** (triangle neighbor & B2-cell connectivity):
    - First integer: `num_tris`.
    - Next `num_tris` rows, each with 12 integers:
      `tri_id  n1 s1 p1  n2 s2 p2  n3 s3 p3  ix_b2  iy_b2`
      where for each edge `m = 1..3`, `nm` is the 1-based neighbor triangle index (`0` if boundary), `sm` is the neighbor edge (`1..3`), `pm` is the EIRENE surface/property flag, and `(ix_b2, iy_b2)` is the associated B2 cell index (`-1` for vacuum triangles outside the B2 plasma grid).
    - *Caution*: `read_fort35()` applies SOLPS single-null poloidal-cut index compression (`if ix > 74: ix -= 2; else if ix > 25: ix -= 1`) matching standard 98-cell EAST/SOLPS-ITER `fort.35` output. For arbitrary meshes without this cut adjustment, use **Mode B (`GridType wide`)**.

#### 2.4 2D B2 Plasma & Electromagnetic Background Fields (`2D_data/*`)
- **Parsed by**: `ReadB2Field()` (`src/Read.cpp`) via `BackgroundFile` (strict validation of record count and index bounds).
- **Format** (standard SOLPS `b2plot` / `2D_data` ASCII export):
  - **Line 1**: Exactly **1 header/comment line** (skipped by `SkipHeader()`, except `fnay_Dplus.dat` — see §2.5).
  - **Lines `2 .. N_poloidal*N_radial + 1`**: Exactly `N_poloidal * N_radial` whitespace-separated rows of 4 columns:
    `ix  iy  k  value`
    - `ix`: integer in `[-1, N_poloidal - 2]` (stored at internal array index `ix + 1`).
    - `iy`: integer in `[-1, N_radial - 2]` (stored at internal array index `iy + 1`).
    - `k`: component/species integer (typically `0`).
    - `value`: floating-point physical value in SI/eV units listed below.

```text
  # Electron density (m@S@-3@N@)
            -1          -1           0  5.080745569519800E+19
             0          -1           0  5.083213948419200E+19
             1          -1           0  7.185194627931400E+19
```

| Relative Path | Physical Quantity | Units | Required? |
|---|---|---|---|
| `2D_data/vol_2D.dat` | B2 cell volume `V` | `m^3` | Always |
| `2D_data/ne_2D.dat` | Electron density `n_e` | `m^-3` | Always |
| `2D_data/te_2D.dat` | Electron temperature `T_e` | `eV` | Always |
| `2D_data/ti_2D.dat` | Ion temperature `T_i` | `eV` | Always |
| `2D_data/ua_Dion_2D.dat` | Parallel `D+` flow velocity `u_||` | `m/s` | Always |
| `2D_data/nDion_2D.data` | `D+` ion density | `m^-3` | Always |
| `2D_data/nDatom_2D.data` | Background `D0` density | `m^-3` | Always |
| `2D_data/tDatom_2D.data` | Background `D0` temperature | `eV` | Always |
| `2D_data/nDmolecule_2D.data` | Background `D2` density | `m^-3` | Always |
| `2D_data/tDmolecule_2D.data` | Background `D2` temperature | `eV` | Always |
| `2D_data/nDmoleculeion_2D.data` | Background `D2+` density | `m^-3` | Always |
| `2D_data/bb_2D.dat` | Total magnetic field `|B|` | `T` | Always |
| `2D_data/bpol_2D.dat` | Poloidal magnetic field `B_pol` | `T` | Always |
| `2D_data/brad_2D.dat` | Radial magnetic field `B_rad` | `T` | Always |
| `2D_data/btor_2D.dat` | Toroidal magnetic field `B_tor` | `T` | Always |
| `2D_data/Ep_2D.dat` | Poloidal electric field `E_pol` | `V/m` | Always |
| `2D_data/Er_2D.dat` | Radial electric field `E_rad` | `V/m` | Always |
| `2D_data/nTion_2D.data`, `tTatom_2D.data`, `tTmolecule_2D.data`, `nTmolecule_2D.data`, `nTatom_2D.data`, `nTmoleculeion_2D.data`, `ua_Tion_2D.dat` | Tritium species background fields | `m^-3`, `eV`, `m/s` | Only if `K_T = 1` |

#### 2.5 Radial `D+` Boundary Ion Flux (`2D_data/fnay_Dplus.dat`, or custom `DBoundaryFluxFile`)
- **Required when**: `K_DBoundarySource = 1` (classical mode only; must be `0` in wide-grid mode).
- **Parsed by**: `DBoundarySourceModel::Load()` (`src/DBoundarySource.cpp`) & `ReadSOLPSIndexedField()` (`src/SOLPSField.cpp`).
- **Mandatory Header Substring**: Line 1 **must contain the literal substring** `Radial particle flux` (e.g., `# Radial particle flux (s@S@-1@N@) D^{+1}`), otherwise loading aborts with an exception!
- **Body**: Exactly `N_poloidal * N_radial` unique rows `ix  iy  0  fnay_value` covering every `(ix, iy)` in `[-1..N_poloidal-2] x [-1..N_radial-2]`.
- **Units & Sign Convention**: `s^-1` (total particle flux across the radial cell face). Outward flux is negative at the PFR boundary (`iy = -1`, `grid_j = 0`, multiplied by `-1`) and positive at the outer SOL boundary (`iy = N_radial - 2`, `grid_j = N_radial - 1`).

```text
  # Radial particle flux (s@S@-1@N@)  D^{+1}
            -1          -1           0  0.000000000000000E+00
             0          -1           0  -1.086879947671800E+19
```

#### 2.6 Per-Triangle Neutral Background Files (`D_0_*_Tri`, `D2_0_*_Tri`)
- **Parsed by**: `T_0_read_Tri()` and `V_0_read_Tri()` (`src/Read.cpp`).
- **Location**: Directly inside `Casepath` (e.g., `case_input/<case>/D_0_n_Tri`).
- **Header**: **NO header line**.
- **Row Count**: Exactly `num_tris` entries (matching `fort.34` or `wide/triangles.txt`).
  - `D_0_n_Tri`, `D2_0_n_Tri`: 1 floating-point number per triangle (`m^-3`).
  - `D_0_T_Tri`, `D2_0_T_Tri`: 1 floating-point number per triangle (`eV`).
  - `D_0_V_Tri`, `D2_0_V_Tri`: 3 floating-point numbers per triangle `vx  vy  vz` (`m/s`).
- *Note*: These are always read at startup even when `K_NNCs = 0` (neutral-neutral collisions disabled). If you do not run neutral-neutral collisions (`K_NNCs = 0`), uniform placeholder values (e.g., `1e10` for density, `0.25` for temperature, `0 0 0` for velocity, repeated `num_tris` times) are valid and do not affect `K_NNCs = 0` transport.

#### 2.7 Target Recycling Flux Profiles (`profiles_data/recycled_neutral_flux_D_{l,r}.data`)
- **Required when**: `GridType classical` and `K_D = 1` (and `*_T_{l,r}.data` if `K_T = 1`).
- **Parsed by**: `TargetRead()` (`src/Read.cpp`).
- **Format**:
  - **Line 1**: 1 comment/header line (e.g., `# Special <ix = -1>`).
  - **Lines `2 .. N_radial + 1`**: `N_radial` rows of 2 columns:
    `radial_coord_m   recycled_flux_s-1`
    (absolute value is taken internally; `_l` is inner target `target = 0..N_radial-1`, `_r` is outer target `target = N_radial..2*N_radial-1`).

```text
  # Special <ix = -1>
   -2.763493722132500E-002  0.000000000000000E+00
   -2.689076635196357E-002  2.058056661365900E+20
```

#### 2.8 Optional Conditional Files (Mode A)
- **`2D_data/ei_Dion_l.data` & `ei_Dion_r.data`** (only if `K_Ei = 1`): Multi-section SOLPS profile containing a header line with substring `D@S@+1@N@` followed by `N_radial` rows of `coord  value`. Not needed when `K_Ei = 2` (CPC baseline).
- **`dn3da.data`** directly inside `Casepath` (only if `K_dn = 2`): 1 header line + `N_radial` rows of `coord  D_perp`. Not needed when `K_dn = 1` (fixed `0.3 m^2/s`).

---

## Mode B: SOLPS-ITER Wide-Grid Mode (`GridType wide`, Requires `make WIDE=1`)

Wide-grid mode supports arbitrary unstructured B2 grids (extended to the main-chamber wall) where B2 cell `c` is stored at pseudo-index `(c, 0)` with `N_poloidal = wide_ncv` and `N_radial = 1`.

### 1. Required Directory Structure

```text
case_input/<wide_case>/
├── shapedata/
│   └── wall_segment.txt               # [Required] Closed material wall polygon (m, clockwise)
├── wide/
│   ├── nodes.txt                      # [Required] Triangle vertex coordinates (m)
│   ├── cells.txt                      # [Required] B2 cell list (internal + guard cells)
│   ├── triangles.txt                  # [Required] Triangle connectivity & B2 cell mapping
│   ├── targets.txt                    # [Required] Recycling B2 faces (targets + wall faces)
│   └── unit_vectors.txt               # [Required] Poloidal/radial unit vectors per B2 cell
├── 2D_data/                           # Same 17 required B2 fields as Mode A, indexed as:
│   └── ...                            #   ix = c - 1 (from -1 to N_poloidal-2), iy = -1, k = 0
├── D_0_n_Tri, D2_0_n_Tri              # [Required] num_tris values
├── D_0_T_Tri, D2_0_T_Tri              # [Required] num_tris values
└── D_0_V_Tri, D2_0_V_Tri              # [Required] num_tris x 3 values
```

> **Files NOT used in Wide-Grid Mode**: `shapedata/com_nx*`, `com_ny*`, `solps_output/fort.33/34/35`, `profiles_data/recycled_neutral_flux_*`, `2D_data/fnay_Dplus.dat`, `ei_Dion_*`, and `dn3da.data`.

### 2. Detailed Formats of `wide/*.txt`

Parsed by `TriMesh::load_wide_mesh()` (`src/Grid.cpp`) and `ReadWideGrid()` (`src/Read.cpp`). Comment lines starting with `#` are skipped after the count line where noted.

1. **`wide/nodes.txt`** (coordinates in **meters `[m]`**, unlike `fort.33`!):
   - Line 1: `num_Nodes`
   - Next `num_Nodes` lines: `index  R_m  Z_m` (`index = 0 .. num_Nodes - 1`).
2. **`wide/cells.txt`**:
   - Line 1: `wide_ncv  wide_nci` (total B2 cells including guard cells; number of internal/physical B2 cells; `N_poloidal` in `setting.log` **must equal `wide_ncv`**).
   - Next `wide_ncv` lines: `index  region  label  R_m  Z_m  volume_m3` (`index = 0 .. wide_ncv - 1`).
3. **`wide/triangles.txt`**:
   - Line 1: `num_tris`
   - Next `num_tris` lines: `index  v0  v1  v2  n0 s0 p0  n1 s1 p1  n2 s2 p2  cell`
     - `v0, v1, v2`: 0-based vertex indices into `nodes.txt`.
     - `n_m, s_m, p_m` (9 integers): 0-based neighbor triangle (`-1` if none), neighbor edge (`0..2`), and boundary flag (`p_m == 3` or `4` designates a recycling target/wall face that MUST appear in `targets.txt`).
     - `cell`: internal B2 cell index (`0 <= cell < wide_nci`).
4. **`wide/targets.txt`**:
   - Line 1: `num_targets` (must be `<= NT_MAX_TARGETS`).
   - Next `num_targets` lines (13 fields):
     `index  label  face  tri  edge  guard_cell  inner_cell  r0  z0  r1  z1  area_m2  ion_flux_s-1`
     - `label`: `1` = inner target (`IT`), `2` = outer target (`OT`), `>= 3` = main-chamber wall (`MCW`), matched by optional `WallLabelSurface` / `WallLabelRecycling` settings.
     - `(r0, z0)` and `(r1, z1)` must match vertices `v[edge]` and `v[(edge+1)%3]` of triangle `tri` within `1e-9 m`.
     - Every triangle edge flagged `3` or `4` in `triangles.txt` must have a matching entry here.
5. **`wide/unit_vectors.txt`**:
   - Line 1: `count` (must equal `N_poloidal = wide_ncv`), followed by 1 header/comment line.
   - Next `count` lines: `index  epx  epy  erx  ery` (poloidal and radial unit vector components in `(R, Z)` plane for each B2 cell, corresponding to EIRENE `fort.46` `pux, puy, pvx, pvy`).
6. **`2D_data/*` in Wide-Grid Mode**:
   - Uses the exact same `ReadB2Field()` 4-column format (`1` header line + `wide_ncv` rows), with `ix = c - 1` (so `ix + 1 == c`) and `iy = -1` (so `iy + 1 == 0`).

---

## Pre-Run Verification Checklist

Before launching `mcnt`, verify:
- [ ] `Outputpath` directory already exists (`mkdir -p Outputfile/my_run`).
- [ ] All directory paths in `setting.log` end with `/`.
- [ ] `N_poloidal` and `N_radial` match the grid dimensions of `2D_data/*` (including guard cells) and do not exceed compile-time `NT_POLOIDAL_GRID` / `NT_RADIAL_GRID`.
- [ ] `wall_segment.txt` vertices are ordered **clockwise**, in **meters**, with line 1 equal to `N_segments + 1`.
- [ ] `fort.33` coordinates (classical mode) are in **centimeters**, whereas `com_nx*`/`com_ny*` and `wide/nodes.txt` are in **meters**.
- [ ] If `K_DBoundarySource = 1`, line 1 of `fnay_Dplus.dat` contains the text `Radial particle flux`.
- [ ] `NT_DATABASE_PATH` points to your database folder (or `Inputfile/database/` is populated in the working directory).
