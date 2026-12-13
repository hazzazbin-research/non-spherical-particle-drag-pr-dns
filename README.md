# PR-DNS Drag Database & Orientation-Aware Shape-Factor Closures for Non-Spherical Particles

Supplementary data and reproducibility package for the manuscript:

> **Computational Fluid Dynamics Modeling of Drag Force Decomposition and Orientation-Aware Shape-Factor Closures for Non-Spherical Particles in Newtonian, Shear-Thinning, and Viscoplastic Fluids**  
> Hazzaz Bin Yousufᵃ, Sayeed Rushdᵇ,*  
> ᵃ Department of Petroleum and Mineral Resources Engineering, Bangladesh University of Engineering and Technology (BUET), Dhaka 1000, Bangladesh  
> ᵇ Department of Chemical Engineering, College of Engineering, King Faisal University (KFU), Al-Ahsa 31982, Saudi Arabia  
> *Corresponding author: mrushd@kfu.edu.sa

## Repository Contents

| File | Description |
| :--- | :--- |
| `Supplementary_Data_EACFM_PR_DNS_and_Validation.xlsx` | Complete 6-tab Excel workbook containing the 292-case PR-DNS dataset, dynamic summary dashboard, ASME 3-grid GCI & confinement/regularization verification runs, 36 archival laboratory source citations, and the SI-normalization formula template. |
| `dataset_v5_transient_re1000.csv` | Machine-readable CSV of all 292 verified 3D PR-DNS runs (filtered from 321 raw solver records) with geometry, fluid properties, mesh counts, force decompositions, and model benchmarks. |
| `eqsphere.py` | Open-source O(1) Python terminal settling velocity solver (bounded bisection in < 25 iterations) implementing the proposed shape-factor closures. |

## Dataset Overview

* **Particle Geometries (7 superquadric families, $d_{\text{eq}} = 0.01\text{ m}$, $V_p = 5.236 \times 10^{-7}\text{ m}^3$):** Reference sphere, superquadric cube, rounded cylinder, prolate spheroid, oblate disc, superquadric blade, and slender rod at incidence angles $\theta \in \{0^\circ, 45^\circ, 90^\circ\}$.
* **Fluid Regimes ($N = 292$ verified PR-DNS cases):**
  * **Newtonian ($N = 90$):** $Re \in [0.1, 1000]$
  * **Power-Law ($N = 98$):** $n \in \{0.6, 1.2\}$, $Re \in [1, 100]$
  * **Herschel–Bulkley ($N = 104$):** $n = 0.6$, $Bi \in [0.3, 100]$, $Re_B \in \{1, 10\}$
* **Calibrated Closure:** $K(\psi, r(\theta)) = C_D / C_{D,\text{sphere}} = \psi^{-0.979}[r(\theta)]^{0.384}$ (MAPE = 17.22%, 5-fold CV = 17.42%, 90% split-conformal band $\pm 43.1\%$), benchmarked against seven literature correlations and 9,493 SI-normalized laboratory measurements (filtered from 11,251 raw records across 36 published sources).

## Reproducing a Simulation Point (ANSYS Fluent 2026 R1)

1. **Domain:** Cylindrical domain of radius $R = 20\,d_{\text{eq}}$ ($0.20\text{ m}$) and axial length $L = 60\,d_{\text{eq}}$ ($0.60\text{ m}$); uniform velocity inlet, zero-gauge pressure outlet, free-slip lateral wall, and no-slip particle surface.
2. **Rheology:** Bercovier–Engelman regularized Herschel–Bulkley model with regularization cutoff $\dot{\gamma}_c = 10^{-5}\text{ s}^{-1}$.
3. **Solver Settings:**
   * **$Re \le 100$ ($N = 274$):** Steady-state laminar SIMPLE with PRESTO! pressure and 2nd-order upwind momentum (residuals $< 10^{-5}$).
   * **$Re = 1000$ ($N = 18$):** Bounded 2nd-order implicit transient PISO ($\Delta t = 0.02\,T_c$, per-step residuals $< 10^{-5}$, $10\,T_c$ washout + $20\,T_c$ time-averaging).

## License & Citation

This dataset is released for academic and engineering research. If you use these data or closures, please cite the associated manuscript in *Engineering Applications of Computational Fluid Mechanics*.
```[cite: 10]
