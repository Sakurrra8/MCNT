# External Atomic & PMI Database Directory (`Inputfile/database/`)

This directory is intentionally **empty** in the clean open-source release so that third-party atomic, molecular, and plasma-material interaction (PMI) data tables are not redistributed without upstream licenses.

Place the required database files here (or set the environment variable `NT_DATABASE_PATH=/path/to/database/` before launching `mcnt`).

## Minimum Required Files for the CPC Baseline (D/D2 on Tungsten, `K_database 2`)

| File | Used When | Format & Upstream Source |
|---|---|---|
| `amjuel.txt` | Always (`K_database 2`) | EIRENE **AMJUEL** polynomial fit database (Forschungszentrum Jülich / SOLPS-ITER distribution) |
| `hydhel.txt` | Always (`K_database 2`, and `DCxProductSampling 1`) | EIRENE **HYDHEL** polynomial fit database (Forschungszentrum Jülich / SOLPS-ITER distribution) |
| `D_on_W` | `K_DWTrimReflection 1` (default `DWTrimDatabase D_on_W`) | EIRENE 84-block (12 energies × 7 angles) TRIM reflection quantile table for D on W |
| `D_W_sputtered.data` | `K_WSputterDiagnostics 1` | 2D physical sputtering yield table `Y(E, theta)` for D on W (e.g., generated from SDTrimSP or Eckstein fits) |
| `Rn_H_on_W_1.00`, `RE_H_on_W_1.00`, `Rn_D_on_W_1.00`, `RE_D_on_W_1.00`, `Rn_T_on_W_1.00`, `RE_T_on_W_1.00`, `Rn_H_on_C_1.00`, `RE_H_on_C_1.00`, `Rn_D_on_C_1.00`, `RE_D_on_C_1.00`, `Rn_T_on_C_1.00`, `RE_T_on_C_1.00` | `K_Reflect 2` (set `K_Reflect 1` to use built-in Eckstein analytical reflection formulas without these legacy tables) | 12×7 TRIM particle/energy reflection coefficient tables |

See [`docs/DATABASE_SETUP.md`](../../docs/DATABASE_SETUP.md) for exact line-offset expectations, file schemas, optional databases (`METHANE`, `AMMONX_Arrh-elast.tex`, Open-ADAS `*.dat`), and how to avoid missing-file errors.
