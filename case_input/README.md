# Case Input Directory (`case_input/`)

This directory is intentionally **empty** in the clean open-source release (no tokamak equilibrium, SOLPS-ITER plasma background, or device-specific wall geometry is redistributed here).

To create and run your own simulation case, create a subdirectory such as `case_input/my_case/`, point `Casepath` in your settings file to `case_input/my_case/`, and populate the files specified in [`docs/CASE_SETUP_GUIDE.md`](../docs/CASE_SETUP_GUIDE.md).

## Expected Directory Tree (Classical SOLPS-ITER `MeshMode 3` Case)

```text
case_input/my_case/
├── shapedata/
│   ├── wall_segment.txt               # Closed material wall polygon (R, Z) in [m], clockwise
│   ├── com_nx1, com_nx2, com_nx3, com_nx4   # B2 quadrilateral vertex R coordinates [m]
│   └── com_ny1, com_ny2, com_ny3, com_ny4   # B2 quadrilateral vertex Z coordinates [m]
├── solps_output/
│   ├── fort.33                        # EIRENE triangle node coordinates (R, Z) in [cm]
│   ├── fort.34                        # EIRENE triangle vertex connectivity (1-based)
│   └── fort.35                        # EIRENE triangle neighbors & B2 cell mapping
├── 2D_data/
│   ├── vol_2D.dat                     # B2 cell volumes [m^3]
│   ├── ne_2D.dat                      # Electron density [m^-3]
│   ├── te_2D.dat                      # Electron temperature [eV]
│   ├── ti_2D.dat                      # Ion temperature [eV]
│   ├── nDion_2D.data                  # D+ density [m^-3]
│   ├── ua_Dion_2D.dat                 # D+ parallel velocity [m/s]
│   ├── nDatom_2D.data                 # Initial/background D0 density [m^-3]
│   ├── tDatom_2D.data                 # Initial/background D0 temperature [eV]
│   ├── nDmolecule_2D.data             # Initial/background D2 density [m^-3]
│   ├── tDmolecule_2D.data             # Initial/background D2 temperature [eV]
│   ├── nDmoleculeion_2D.data          # Initial/background D2+ density [m^-3]
│   ├── bb_2D.dat                      # Total magnetic field |B| [T]
│   ├── bpol_2D.dat                    # Poloidal magnetic field B_pol [T]
│   ├── brad_2D.dat                    # Radial magnetic field B_rad [T]
│   ├── btor_2D.dat                    # Toroidal magnetic field B_tor [T]
│   ├── Ep_2D.dat                      # Poloidal electric field E_pol [V/m]
│   ├── Er_2D.dat                      # Radial electric field E_rad [V/m]
│   └── fnay_Dplus.dat                 # Required if K_DBoundarySource=1: radial D+ flux [s^-1]
├── profiles_data/
│   ├── recycled_neutral_flux_D_l.data # Inner target recycled D flux profile [s^-1]
│   └── recycled_neutral_flux_D_r.data # Outer target recycled D flux profile [s^-1]
├── D_0_n_Tri                          # Per-triangle background D0 density [m^-3]
├── D2_0_n_Tri                         # Per-triangle background D2 density [m^-3]
├── D_0_T_Tri                          # Per-triangle background D0 temperature [eV]
├── D2_0_T_Tri                         # Per-triangle background D2 temperature [eV]
├── D_0_V_Tri                          # Per-triangle background D0 velocity (vx, vy, vz) [m/s]
└── D2_0_V_Tri                         # Per-triangle background D2 velocity (vx, vy, vz) [m/s]
```

For exact headers, units, indexing conventions, optional files (`K_T=1`, `K_Ei=1`, `K_dn=2`), and **Wide-Grid (`GridType wide`)** layouts, see [`docs/CASE_SETUP_GUIDE.md`](../docs/CASE_SETUP_GUIDE.md).
