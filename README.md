# coolingTowerSimpleFoam

Two-dimensional steady-state OpenFOAM solver and post-processing scripts for cross-flow induced-draft wet cooling towers retrofitted with passive porous metallic thermosyphon condensers.

This repository accompanies the manuscript:
> **Energy, exergy, environmental, and economic assessment of thermosyphon vapor recovery and cooling-tower replacement using material flow cost accounting and computational fluid dynamics**  
> M. Daryani, M. Gheshlaghi, E. Fatehifar, N. Farzan (*manuscript under review*).

*Note: Proprietary plant water-balance logs from the industrial chlor-alkali facility are excluded under confidentiality agreements. This repository provides the open-source CFD solver, structured mesh definitions, template case setup, GCI verification script, and anonymized summary dataset required to reproduce the numerical simulations.*

---

## Model Overview

`coolingTowerSimpleFoam` is a custom incompressible steady-state SIMPLE solver developed for **OpenFOAM v2606** (OpenCFD/ESI branch). It solves coupled moist-air and falling-water transport on a 2D symmetric half-cell cross-section of a 600 RT cross-flow cooling tower ($x \in [0, 2.61]\text{ m}$, $y \in [0, 3.98]\text{ m}$, axial cell depth $L_z = 3.00\text{ m}$):

- **Turbulence:** $k\text{-}\omega$ SST (`kOmegaSST`), with $\text{Pr}_t = 0.85$, $\text{Sc}_t = 0.70$, and 5% inlet turbulence intensity.
- **Buoyancy:** Extended Boussinesq approximation incorporating thermal and water-vapor solutal density gradients ($\beta_Y = 0.6078$).
- **Porous Resistance:** Implicit Darcy-Forchheimer momentum sink in both the corrugated PVC packing fill (`fill_zone`) and the parallel porous metallic thermosyphon condenser (`ts_zone`).
- **Evaporative Cooling:** Coupled Eulerian falling-water temperature equation ($T_w$) aligned with the $5.6^\circ$ fill slope at $G_w = 7.3944\text{ kg m}^{-2}\text{ s}^{-1}$, driven by the Merkel-Poppe mass-transfer potential ($K_a = 0.836\text{ kg m}^{-3}\text{ s}^{-1}$, $\text{Le}_f = 0.865$).
- **Thermosyphon Condensation:** Volumetric condensation sink $S_{m,\mathrm{cond}} = -C_{\mathrm{cond}}\rho_0 \max(Y_v - Y_{\mathrm{sat}}(T), 0)$ coupled with latent heat release and passive heat rejection to ambient-cooled evaporator surfaces ($T_{\mathrm{ts}} = T_{a,\mathrm{in}} + 2.5\text{ K}$).

---

## Repository Structure

```text
coolingTowerSimpleFoam-E4/
├── solver/                  # C++ source code for coolingTowerSimpleFoam (OpenFOAM v2606)
│   ├── coolingTowerSimpleFoam.C
│   ├── createFields.H
│   ├── UEqn.H
│   ├── pEqn.H
│   ├── TEqn.H
│   ├── YvEqn.H
│   ├── TwEqn.H
│   └── Make/
│       ├── files
│       └── options
├── case_template/           # Ready-to-run OpenFOAM case (Cool Season, Case 6, eps_p = 0.80)
│   ├── 0/                   # Initial & boundary conditions (U, p_rgh, T, Yv, Tw, k, omega, nut, alphat)
│   ├── constant/            # g, transportProperties, turbulenceProperties, towerProperties
│   └── system/              # blockMeshDict (fine grid, 40,096 cells), controlDict, fvSchemes, fvSolution
├── scripts/
│   ├── gci_verification.py  # Celik et al. (2008) 3-grid GCI calculation & plant validation check
│   └── postprocess_fields.py# Pure-Python OpenFOAM field reader & 2D contour plotting script
├── data/
│   └── cfd_summary_10cases.csv  # Summary metrics for all 10 production runs on the fine grid
├── CITATION.cff
└── README.md
```

---

## Requirements

- **OpenFOAM:** v2606 (OpenCFD/ESI release, tested on Ubuntu Linux with GCC).
- **Python (optional, for post-processing scripts):** Python 3.9+ with `numpy`, `scipy`, and `matplotlib`.

---

## Compilation and Execution

### 1. Compile the Solver

Source your OpenFOAM v2606 environment and compile with `wmake`:

```bash
source /usr/lib/openfoam/openfoam2606/etc/bashrc
cd solver
wmake
```

The compiled executable `coolingTowerSimpleFoam` will be placed in `$FOAM_USER_APPBIN`.

### 2. Generate the Mesh and Run the Template Case

```bash
cd ../case_template
blockMesh
checkMesh
coolingTowerSimpleFoam > log.solver 2>&1
```

To switch between the baseline wet tower and the thermosyphon retrofit, edit `tsActive` (`false` or `true`) and the corresponding climatic/porosity parameters in `constant/towerProperties` and `0/`.

### 3. Verify GCI Metrics and Post-Process Results

```bash
python3 scripts/gci_verification.py
python3 scripts/postprocess_fields.py case_template
```

---

## Verification & Validation Summary

Grid independence was verified across three conformal structured grids (coarse: 9,668 cells; medium: 19,798 cells; fine: 40,096 cells; max skewness = 0.303) on the moderate-season plant operating state ($T_{a,\mathrm{in}} = 25.85^\circ\text{C}$, $\text{RH} = 27\%$, $T_{w,\mathrm{in}} = 309.80\text{ K}$, $P_0 = 86.1\text{ kPa}$):

| Variable | Coarse (9,668) | Medium (19,798) | Fine (40,096) | $\text{GCI}_{\text{fine}}^{21}$ (%) | Plant Data | Deviation |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $T_{w,\mathrm{out}}$ (K) | 305.209 | 305.180 | 305.161 | 0.014 | 305.10 | $+0.061\text{ K}$ |
| Cooling range $R$ (K) | 4.591 | 4.620 | 4.639 | 0.948 | 4.700 | $-1.29\%$ |
| $\dot{m}_{\mathrm{evap}}$ ($\text{kg s}^{-1}\text{ m}^{-1}$) | 0.06691 | 0.06692 | 0.06690 | 0.035 | — | — |
| $\Delta P_{\mathrm{stat}}$ (Pa) | 130.22 | 128.87 | 126.33 | 2.857 | 140.0 | $-9.76\%$ |

---

## License

This project is released under the GNU General Public License v3.0 (GPL-3.0) to maintain compatibility with OpenFOAM.
