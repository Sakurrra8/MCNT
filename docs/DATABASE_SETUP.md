# External Atomic, Molecular & PMI Database Setup (`Inputfile/database/`)

MCNT relies on standard fusion plasma atomic, molecular, and plasma-material interaction (PMI) databases (EIRENE AMJUEL/HYDHEL, TRIM reflection tables, and physical sputtering yield tables). To respect upstream licenses, **no third-party database files are redistributed in this repository**. This guide explains every file MCNT reads, where to obtain it, and the exact schema required.

---

## 1. Path Resolution & Startup Order (Important!)

Because the `EIRENE` and `ADAS` reaction objects in `src/Global.cpp` are constructed during **C++ static initialization** (before `main()` reads `setting.log`):

- **Recommended practice**: Always set the environment variable `NT_DATABASE_PATH` to your database directory (or run `mcnt` from the repository root with files placed in `Inputfile/database/`):

```bash
export NT_DATABASE_PATH=/path/to/your/database
./bin/mcnt config/my_setting.log Outputfile/my_run/
```

- **Search order at runtime**:
  1. `EIRENE` (`amjuel.txt`, `hydhel.txt`, `METHANE`, `AMMONX_Arrh-elast.tex`): searches `$NT_DATABASE_PATH`, then `Inputfile/database/`, then `database/`.
  2. `ADAS` (`*.dat`, only needed when `K_database = 1`): searches `$NT_DATABASE_PATH`, then `Inputfile/database/`. *(If `K_database = 2` and ADAS files are absent, startup prints non-fatal `"Cannot open ADAS file"` messages to `stderr`; these do not affect EIRENE-mode runs.)*
  3. `DWTrimReflection` (`D_on_W`, plus optional `TrimTables`) and `Reflect` (`K_Reflect = 2/3`): read from `Inputpath + "database/"` (configured in `setting.log`).
  4. Sputtering yield table (`D_W_sputtered.data`): read from `Databasepath + "D_W_sputtered.data"` (defaults to `Inputpath + "database/D_W_sputtered.data"`).

---

## 2. Minimum Required Databases for D/D2 on Tungsten (CPC Baseline)

To run a pure deuterium (`K_D = 1`, `K_Wallelement = 1`) simulation with EIRENE rates (`K_database = 2`), full 3D TRIM reflection (`K_DWTrimReflection = 1`), and tungsten sputtering diagnostics (`K_WSputterDiagnostics = 1`), set `K_Reflect = 1` (built-in Eckstein fallback for unused species) and supply **only these 4 files**:

### 2.1 `amjuel.txt` (EIRENE AMJUEL Database)
- **Upstream source**: Standard EIRENE / SOLPS-ITER distribution (`amjuel.tex` copied or symlinked as `amjuel.txt`), maintained by Forschungszentrum Jülich (D. Reiter, *The Data File AMJUEL*).
- **Parser**: `EIRENE::EIRENE(Fit, Num, "amjuel")` (`src/EIRENE.cpp`), reading polynomial fit coefficients at the fixed 0-based line offsets defined in `src/Global.cpp`:

| C++ Symbol | Fit Type | 0-Based Line Offset | Reaction |
|---|---|---:|---|
| `R0_3T_H0` | H.0 | 989 | `p + H2` interaction potential |
| `R0_3T_H1` | H.1 | 1334 | `p + H2` elastic cross-section |
| `R2_2_14_H2`, `R2_2_17_H2`, `R3_2_3_H2` | H.2 | 2157, 2188, 2253 | `e + H2+`, `p + H2` rate fits |
| `R0_3T_H3`, `R0_3D_H3`, `R3_1_8_H3`, `R3_2_3_H3` | H.3 | 2972, 3026, 3683, 3841 | Heavy-particle elastic & CX (`p+H`, `p+H2`) |
| `R2_1_5_H4`, `R2_1_8_H4`, `R2_2_5_H4`, `R2_2_5g_H4`, `R2_2_9_H4`, `R2_2_10_H4`, `R2_2_11_H4`, `R2_2_12_H4`, `R2_2_14_H4`, `R3_2_3{r,d,i}_H4`, `R7_2_3{a,b}_H4`, `R2_2_17{r,d}_H4` | H.4 | 4156 .. 7061 | Electron-impact ionization, recombination, dissociation, MAR/MAD/MAI |
| `R2_2_14_H8` | H.8 | 7147 | `e + H2+` energy-weighted rate |
| `R2_1_5_H10`, `R2_1_8_H10` | H.10 | 7843, 7962 | Ionization & recombination radiation/energy loss |

> **Version Note**: Use the standard SOLPS-ITER `amjuel.tex` whose line numbers match the offsets above (in `src/Global.cpp`). If your local `amjuel.tex` comes from a different revision with shifted line numbers, verify that each offset lands on the corresponding `a0`/`b0` coefficient block, or update the line numbers in `src/Global.cpp`.

### 2.2 `hydhel.txt` (EIRENE HYDHEL Database)
- **Upstream source**: Standard EIRENE / SOLPS-ITER distribution (`hydhel.tex` copied or symlinked as `hydhel.txt`).
- **Used by**:
  - `R5_3_1_H3` (line 5533, He+ + He CX, optional).
  - `DCxProductSampling = 1` and `--source-cx-paired` (`CxReactionSampler.h` / `SourceFirstEvent.cpp`), which reads HYDHEL H.1 reaction `3.1.8` (`p + H -> H + p` resonant CX cross-section) and verifies coefficient `a0 = -32.74123792568` with bounds `[0.1, 5e5] eV`.

### 2.3 `D_on_W` (EIRENE 84-Block 3D TRIM Reflection Table)
- **Upstream source**: Standard EIRENE TRIM reflection database (`D_on_W` from the SOLPS-ITER / EIRENE TRIM data package; additional tables such as `D_on_Fe`, `D_on_C` can be specified via `TrimTables` in wide-grid mode).
- **Parser**: `DWTrimReflection::Load()` (`src/Reflect.cpp`).
- **Format**:
  - Exactly **84 blocks** arranged as **12 incident energies × 7 incident polar angles** (outer loop = energy, inner loop = angle).
  - Each block consists of:
    1. **Header line** (7 or 8 floats): `Z_proj  M_proj  Z_targ  M_targ  E0_eV  theta0_deg  R_N  [R_E]` (must satisfy `|Z_proj - 1| <= 1e-8` and `|M_proj - 2.01| <= 0.02`, e.g., `1 2.014 74 183.84 ...`).
    2. **1 row** of 5 (or 7) quantiles for reflected energy `E_refl` (`q = 0.1, 0.3, 0.5, 0.7, 0.9` [, `0.0`, `1.0`]).
    3. **5 rows** (one per energy quantile) of 5 (or 7) quantiles for `cos(theta_polar)`.
    4. **25 rows** (5 energy quantiles × 5 polar quantiles) of 5 (or 7) quantiles for `cos(phi_azimuth)`.

### 2.4 `D_W_sputtered.data` (Physical Sputtering Yield Table `Y(E, theta)`)
- **Upstream source**: Generated by **SDTrimSP** (IPP Garching, e.g., SDTrimSP v6.00) or analytical Eckstein/Bohdansky sputtering yield fits evaluated on a 2D `(E, theta)` grid for `D -> W`.
- **Parser**: `WallImpactTracker::loadYieldTable()` (`src/WallImpactTracker.cpp`), called from `Prepare()` when `K_WSputterDiagnostics = 1`.
- **Units & Interpolation**:
  - Incident energy `E` in **electron-volts `[eV]`**, strictly ascending.
  - Incidence angle `theta` in **degrees `[deg]`** measured from surface normal (`0 = normal`, `90 = grazing`), strictly ascending (`>= 2` angles).
  - Bilinear interpolation inside the table; out-of-range energies/angles are clamped to table bounds (`yield_out_of_range_policy = "clamp_to_table"`).
- **Format**:
  - **Header line**: `# energy(eV) <theta_1> <theta_2> ... <theta_M>` (or an uncommented first line containing only the `M` angle values).
  - **Data rows**: `<E_i>  <Y(E_i, theta_1)>  <Y(E_i, theta_2)> ... <Y(E_i, theta_M)>` (dimensionless sputtered W atoms per incident D atom).

```text
# energy(eV)   0.0    15.0    30.0    45.0    60.0    75.0    85.0
150.0          0.0000 0.0000  0.0000  0.0000  0.0000  0.0000  0.0000
250.0          0.0001 0.0001  0.0002  0.0003  0.0005  0.0004  0.0001
500.0          0.0012 0.0013  0.0016  0.0023  0.0036  0.0041  0.0015
```

*(Synthetic illustration only — replace with real SDTrimSP / Eckstein data.)*

---

## 3. Optional Databases (Only When Corresponding Switches Are Enabled)

| Switch / Feature | Required Files in `Inputfile/database/` | Notes |
|---|---|---|
| `K_Reflect = 2` (legacy reflection tables) | `Rn_{H,D,T}_on_{W,C}_1.00`, `RE_{H,D,T}_on_{W,C}_1.00` (12 files) | Each file has 7 angle values on line 1, followed by 12 rows of `E_eV` + 7 values. **Not needed for D-on-W if you set `K_Reflect = 1` and `K_DWTrimReflection = 1`.** |
| `K_Reflect = 3` (25×11 TRIM grids) | `E_input.txt` (25 energies), `angle.txt` (11 angles), `{hw,dw,tw}_{rn,re}.dat` | Legacy W-wall reflection grid. |
| `K_Methane = 1` | `METHANE` | EIRENE methane reaction database (line offsets 1020..1645 in `src/Global.cpp`). |
| `K_NNCs = 1` | `AMMONX_Arrh-elast.tex` | EIRENE neutral-neutral elastic collision database (line offsets 1026..1050). |
| `K_database = 1` (Open-ADAS rates) | `scd12_h.dat`, `acd12_h.dat`, `ccd96_d.dat`, `plt12_h.dat`, `prb12_h.dat`, `prc96_d.dat` (plus `*_t.dat`, `*_he.dat`, `*_c.dat`, `*_ar.dat`, `*_b.dat`, `*_li.dat` as needed) | Standard Open-ADAS `adf11` format (`log10(cm^-3)` density grid, `log10(eV)` temperature grid, `log10(cm^3/s)` rate table; converted to SI internally in `src/ADAS.cpp`). |
