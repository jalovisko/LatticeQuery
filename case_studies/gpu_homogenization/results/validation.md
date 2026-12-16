# Validation of the FFT homogenization solver

Device: GPU (CuPy/cuFFT). Solid: E = 1, nu = 0.3. Voids: 1e-3 x solid stiffness unless noted. Grid: 65^3 unless noted.

## 1. Laminate against the exact solution

Layered solid/void cell; the exact effective stiffness follows from Backus averaging.

| solid fraction | max error / max entry | CG iterations |
|---|---|---|
| 0.2462 | 1.5e-14 | 1 |
| 0.4923 | 1.4e-14 | 1 |

## 2. Simple cubic struts against slender-beam theory

For thin straight struts, axial stiffness is carried by the struts along the load: E_x ~ E_s * pi r^2 (cell size 1). The excess comes from the nodes, the stiff voids and voxelisation.

| strut radius | void stiffness | E_x (FFT) | E_s pi r^2 | difference | CG iterations |
|---|---|---|---|---|---|
| 0.1 | 0.001 | 0.03518 | 0.03142 | +12.0% | 188 |
| 0.1 | 0.0001 | 0.03396 | 0.03142 | +8.1% | 560 |
| 0.15 | 0.001 | 0.07769 | 0.07069 | +9.9% | 199 |
| 0.15 | 0.0001 | 0.07640 | 0.07069 | +8.1% | 577 |

## 3. Gyroid sheet (thickness 0.1 cell): grid convergence

| grid | solid fraction | C11 | C12 | C44 | E | seconds |
|---|---|---|---|---|---|---|
| 33^3 | 0.2939 | 0.15135 | 0.06901 | 0.04806 | 0.10813 | 0.4 |
| 49^3 | 0.2947 | 0.15456 | 0.07043 | 0.04893 | 0.11047 | 0.7 |
| 65^3 | 0.2941 | 0.15519 | 0.07065 | 0.04907 | 0.11099 | 2.4 |
| 97^3 | 0.2944 | 0.15644 | 0.07121 | 0.04948 | 0.11188 | 12.8 |
| 129^3 | 0.2943 | 0.15692 | 0.07141 | 0.04965 | 0.11225 | 26.1 |

Finest grid:

* Bulk modulus 0.09991 <= Hashin-Shtrikman upper bound 0.11422: yes
* Shear modulus 0.04676 <= Hashin-Shtrikman upper bound 0.06894: yes
* Cubic symmetry: C11/C22/C33 spread 1.3e-13, largest non-cubic entry 3.7e-05 of C11
* Zener anisotropy ratio 2 C44 / (C11 - C12) = 1.161 (1 = isotropic)
* E along [100] 0.11225, along [111] 0.12778

## 4. Sensitivity to the void stiffness (gyroid)

| void stiffness | E | CG iterations | seconds |
|---|---|---|---|
| 0.01 | 0.12435 | 77 | 0.8 |
| 0.001 | 0.11099 | 228 | 2.2 |
| 0.0001 | 0.10747 | 685 | 6.8 |

## 5. GPU against CPU (gyroid, 33^3)

Largest difference 1.7e-14; GPU 0.39 s, CPU 7.17 s (18x).

## 6. Density sweep (sheet thickness 0.03 to 0.2 of the cell)

18 cells in 39 s (2.2 s each). Data: `density_sweep.csv`, plot: `density_sweep.png`.

Power-law fit E / E_s = C rho^n (Gibson-Ashby form):

| surface | direction | C | n |
|---|---|---|---|
| gyroid | E100 | 0.562 | 1.29 |
| gyroid | E111 | 0.658 | 1.32 |
| schwartz_p | E100 | 0.529 | 1.48 |
| schwartz_p | E111 | 0.629 | 1.16 |

