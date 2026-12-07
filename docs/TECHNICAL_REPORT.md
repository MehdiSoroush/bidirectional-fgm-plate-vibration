---
title: "Linear and Nonlinear Vibration of Bidirectionally Functionally Graded Plates"
subtitle: "Analytical foundations, modal verification and spatial variational reduction"
author: "Mehdi Soroush"
date: "Research 2018–2020 • Computational development 2026 • December 2026 revision"
---

# Abstract

The vibration of rectangular plates with in-plane bidirectional material gradation is investigated through complementary analytical and computational models. The historical investigation employed classical plate kinematics, von Kármán membrane strains, an Airy stress function, Galerkin projection, perturbation methods and numerical response calculations. The subsequent linear study uses a spatially varying Kirchhoff–Love Rayleigh–Ritz formulation and recorded Abaqus 2021 shell benchmarks. For five retained nodal fields, encompassing 18,165 displacement samples, enriched Ritz modal assurance criteria range from 0.99996293 to 0.99998717, while frequency differences relative to Ritz range from −2.824% to −3.420%. Six historical nonlinear coefficient pairs are reconstructed and independently checked algebraically. A distinct spatial variational model minimizes membrane energy for immovable in-plane supports. Its cubic-to-linear stiffness ratio varies with gradation, whereas the area-averaged historical model has an invariant ratio at fixed geometry. Three reconstructed forced oscillator histories and conservative-period calculations are numerically verified. These results establish linear modal agreement and numerical consistency of the reduced models, not experimental or nonlinear shell validation.

**Keywords:** functionally graded plates; Kirchhoff–Love theory; von Kármán strains; Rayleigh–Ritz; modal assurance criterion; cubic oscillator; membrane condensation.

# Research scope and physical system

The 2018–2020 analytical study [1,2] investigated finite-amplitude vibrations, resonance and forced response. The 2026 computational work reconstructs selected historical coefficients, establishes linear modal comparisons and develops a separate spatial nonlinear reduction. The original October 2026 technical report [3] is retained as an archival edition. The historical figures reproduced below are evidence from that report, not newly computed numerical histories.

The reference plate occupies $\Omega=[0,a]\times[0,b]$, with $a=b=0.8\,\mathrm m$ and $h=0.04\,\mathrm m$. The transverse displacement vanishes along the perimeter. The linear shell model uses minimal in-plane pins to remove rigid-body motion, whereas the spatial nonlinear model adopts immovable edges. These restraints are not interchangeable for membrane stiffness.

$$
V_c(x,y)=(x/a)^\alpha(y/b)^\beta,\qquad \alpha,\beta\ge0.
$$

For either constituent property $S=E,\rho$,

$$
S(x,y)=S_m+(S_c-S_m)V_c(x,y),\qquad
\overline V_c=\frac{1}{(1+\alpha)(1+\beta)}.
$$

| Property | Ceramic: alumina | Metal: aluminum |
|:--|--:|--:|
| Young's modulus (GPa) | 380 | 70 |
| Density (kg/m³) | 3800 | 2700 |
| Poisson ratio | 0.30 | 0.30 |

The idealized rule of mixtures is not a microstructure-calibrated constitutive law. The $(0,0)$ limit is homogeneous ceramic. Increasing symmetric gradation $p=\alpha=\beta$ reduces the average ceramic fraction; at $p=1,5,10$ it is 25%, 2.778% and 0.826%, respectively.

![Ceramic volume fraction for selected symmetric gradations, retained from the October 2026 report [3].](historical_figures/gradation.png){width=95%}

# Historical nonlinear analytical investigation

The mid-surface von Kármán strains are

$$
\begin{aligned}
\epsilon_{xx}&=u_{,x}+\tfrac12w_{,x}^2,\\
\epsilon_{yy}&=v_{,y}+\tfrac12w_{,y}^2,\\
\gamma_{xy}&=u_{,y}+v_{,x}+w_{,x}w_{,y}.
\end{aligned}
$$

The historical study introduced an Airy stress function and applied Galerkin reduction, homotopy perturbation and multiple scales, supplemented by numerical integrations. The methods concern nonlinear membrane–bending coupling; the historical resonance branches and excitation conditions have not been independently reproduced from the native notebooks. References [4,5] provide general background on nonlinear oscillations and plate theory.

![Historical amplitude–frequency response families for selected gradations, reproduced unchanged from Figure 2 of [3]. The original response data are not reconstructed from the image.](historical_figures/resonance.png){width=70%}

![Historical forced-response histories at two excitation frequencies, reproduced unchanged from Figure 3 of [3]. These are distinct from the reconstructed oscillator histories in Section 5.](historical_figures/forced.png){width=86%}

# Linear plate formulation and recorded finite-element benchmarks

## Rayleigh–Ritz discretization

With $\phi_{mn}=\sin(m\pi x/a)\sin(n\pi y/b)$, the transverse field is expanded over $N^2$ basis functions. Let $D=Eh^3/[12(1-\nu^2)]$. The stiffness and mass entries are

$$
\begin{aligned}
M_{ij}&=\int_\Omega \rho h\phi_i\phi_j\,d\Omega,\\
K_{ij}&=\int_\Omega D[\phi_{i,xx}\phi_{j,xx}
+\phi_{i,yy}\phi_{j,yy}\\
&\quad+\nu(\phi_{i,xx}\phi_{j,yy}+\phi_{i,yy}\phi_{j,xx})
+2(1-\nu)\phi_{i,xy}\phi_{j,xy}]\,d\Omega.
\end{aligned}
$$

The symmetric generalized eigenproblem is $\mathbf K\mathbf c=\omega^2\mathbf M\mathbf c$. Tensor-product Gauss–Legendre integration is used; the reference solution uses $N=10$ and 48 quadrature points per direction. The homogeneous simply supported fundamental frequency is

$$
f_{11}=\frac{\pi}{2}(a^{-2}+b^{-2})\sqrt{\frac{D}{\rho h}}.
$$

The recorded Abaqus 2021 model uses S4R elements with material properties assigned at element centroids. The first transverse mode is identified from U3, not from an assumed mode number. The shell and classical bending formulations differ; shear deformation, inertia representation and discretization may contribute to frequency offsets, but their effects have not been independently separated.

## Mesh and thickness studies

| Homogeneous mesh | Recorded S4R frequency (Hz) |
|:--|--:|
| 20 × 20 | 578.76 |
| 40 × 40 | 576.98 |
| 80 × 80 | 576.50 |

The 40-to-80 refinement changes frequency by −0.083%. The remaining difference relative to the homogeneous classical value of 594.18074 Hz is approximately −2.98% at the finer mesh.

![Homogeneous mesh refinement, based on the recorded S4R frequencies.](../results/figures/homogeneous_mesh_convergence.png){width=85%}

| Thickness (mm) | $a/h$ | Classical (Hz) | S4R (Hz) |
|--:|--:|--:|--:|
| 40 | 20 | 594.18074 | 576.98 |
| 20 | 40 | 297.09037 | 293.64 |
| 10 | 80 | 148.54519 | 147.94 |

![Thickness dependence of the fundamental frequency.](../results/figures/thickness_comparison.png){width=85%}

The classical-relative difference falls from 2.895% to approximately 0.407% in magnitude. For graded cases (1,1) and (5,5), refinement from 40 to 80 elements per edge changes the recorded frequencies from 391.20 to 390.86 Hz and from 305.98 to 305.71 Hz. Exchanging the gradation directions on the square plate yields the same linear eigenfrequency: 323.58 Hz for both recorded (1,5) and (5,1) configurations.

## Symmetric gradation sweep

| $p$ | Frequency (Hz) | Recorded sine MAC | Residual (%) | Nodal peak (m) |
|--:|--:|--:|--:|:--|
| 0 | 576.98 | 0.99998717 | 0.358 | (0.40, 0.40) |
| 0.5 | 458.42 | 0.99249795 | 8.661 | (0.38, 0.38) |
| 1 | 391.20 | 0.98689444 | 11.448 | (0.36, 0.36) |
| 2 | 337.07 | 0.99096797 | 9.504 | (0.36, 0.36) |
| 3 | 318.74 | 0.99534233 | 6.825 | (0.38, 0.38) |
| 5 | 305.98 | 0.99852759 | 3.837 | (0.40, 0.38) |
| 10 | 297.89 | 0.99978141 | 1.478 | (0.40, 0.40) |

These are recorded 40×40 results. The seven raw displacement fields are not all retained: only the (0,0) and (1,1) 40×40 fields in this table were independently recomputed from nodal exports in the current qualification. Nodal peak positions are not subelement interpolations. The minimum recorded sine MAC occurs at the sampled $p=1$, not a determined continuous optimum. The aluminum-like limiting frequency estimate of about 293.54 Hz is a stiffness–mass scaling of the 80×80 alumina shell result, not a separate simulation.

![Recorded frequency variation with symmetric material gradation.](../results/figures/frequency_vs_gradation.png){width=85%}

![Recorded seven-case single-sine MAC trend, retained from [3].](historical_figures/sine_mac.png){width=85%}

## Full modal comparison

The unweighted nodal MAC [6] and best-fit residual are

$$
\operatorname{MAC}(u,v)=\frac{(u^Tv)^2}{(u^Tu)(v^Tv)},\quad
s=\frac{u^Tv}{v^Tv},\quad
e=\frac{\|u-sv\|_2}{\|u\|_2}=\sqrt{1-\operatorname{MAC}}.
$$

All five retained displacement fields are complete planar structured meshes with zero normalized perimeter U3. The frequencies below are recorded shell values and independently calculated Ritz frequencies, not new Abaqus runs.

| Gradation | Mesh | Ritz (Hz) | S4R (Hz) | Sine MAC | Ritz MAC |
|:--|:--|--:|--:|--:|--:|
| (0,0) | 40² | 594.18074 | 576.98 | 0.99998717 | 0.99998717 |
| (1,1) | 40² | 402.57036 | 391.20 | 0.98689444 | 0.99998642 |
| (1,1) | 80² | 402.57036 | 390.86 | 0.98687466 | 0.99998575 |
| (1,5) | 40² | 334.65096 | 323.58 | 0.99391837 | 0.99997379 |
| (5,5) | 80² | 316.53602 | 305.71 | 0.99852323 | 0.99996293 |

The enriched residuals range from 0.3583% to 0.6088%. The recorded shell frequencies are 2.824–3.420% below the corresponding Ritz values. MAC does not measure frequency error, shell rotations or nonlinear predictive accuracy.

![Best-fit displacement residuals across the five recorded meshes.](../results/figures/mac_enrichment.png){width=90%}

![Recorded and fitted first-mode fields for (1,1); the difference panel uses a separate scale.](../results/figures/mode_shape_11.png){width=95%}

![Recorded and fitted first-mode fields for (1,5).](../results/figures/mode_shape_15.png){width=95%}

![Centerline comparison for (1,1), retained from the October report [3].](historical_figures/centerline11.png){width=86%}

![Centerline comparison for (1,5), retained from [3].](historical_figures/centerline15.png){width=86%}

The original report records the following selected Ritz coefficients normalized by the leading coefficient. Equal (2,1) and (1,2) terms reflect square-domain exchange symmetry for (1,1); their inequality for (1,5) reflects directional gradation.

| $(m,n)$ | (1,1) | (1,5) |
|:--|--:|--:|
| (1,1) | 1.00000 | 1.00000 |
| (2,1) | +0.08119 | +0.03024 |
| (1,2) | +0.08119 | +0.07365 |
| (2,2) | −0.00411 | −0.01251 |
| (3,1) | +0.00953 | +0.00173 |
| (1,3) | +0.00953 | −0.01119 |

![Selected normalized modal coefficients from [3].](historical_figures/coefficients.png){width=86%}

# Reconstructed area-averaged nonlinear model

The dimensional single-coordinate model uses $w=q(t)\sin(k_xx)\sin(k_yy)$, where $q$ is center displacement in metres for the fundamental mode. The effective properties in this reconstruction are area averages. The oscillator is undamped:

$$
\ddot q+Pq+Qq^3=F\sin(\Omega t).
$$

For the symmetric rotary-inertia convention, $R=1+h^2(k_x^2+k_y^2)/12$, and

$$
M=\frac{\bar\rho habR}{4},\quad
K_b=\frac{\bar E h^3 ab(k_x^2+k_y^2)^2}{48(1-\nu^2)},\quad P=K_b/M.
$$

Algebraic simplification of the transcribed Airy coefficients gives

$$
\frac QP=\frac{12}{h^2(k_x^2+k_y^2)^2}
\left[\frac{k_x^4+k_y^4+2\nu k_x^2k_y^2}{8}
+\frac{(1-\nu^2)(k_x^4+k_y^4)}{16}\right].
$$

For fixed geometry and Poisson ratio the area-averaged material parameters cancel. For the square baseline $Q/P=822.65625\,\mathrm{m}^{-2}$. The six recorded coefficient pairs below are reproduced by the Python reconstruction within the declared regression tolerance (relative $3\times10^{-6}$). This algebraic check does not independently establish the original Airy stress solution or its restraints.

| $a/h$ | $b/a$ | $(\alpha,\beta)$ | Recorded $P$ ($10^6\,\mathrm{s}^{-2}$) | Recorded $Q$ ($10^9\,\mathrm{m}^{-2}\mathrm{s}^{-2}$) |
|--:|--:|:--|--:|--:|
| 20 | 1 | (0,0) | 13.8808 | 11.4191 |
| 20 | 1 | (1,0) | 9.60979 | 7.90555 |
| 20 | 1 | (1,1) | 6.88208 | 5.66158 |
| 20 | 1 | (0.5,0.5) | 9.04429 | 7.44034 |
| 15 | 1 | (0.5,0.5) | 28.4936 | 23.4405 |
| 20 | 1.5 | (0.5,0.5) | 4.72292 | 4.26359 |

## Rotary inertia, pressure projection and coordinate normalization

For the homogeneous square plate, the classical frequency is 594.18074 Hz; retaining only the x-direction rotary term gives approximately 593.57081 Hz, and the symmetric term gives 592.96276 Hz. The x-only linear coefficient exceeds the symmetric value by 0.2052%. The corresponding frequency difference is about 0.608 Hz.

For uniform physical pressure $p(t)$, virtual work yields

$$
L(t)=p(t)\int_\Omega\phi\,d\Omega,\qquad
\int_\Omega\phi\,d\Omega=
\frac{ab[1-(-1)^m][1-(-1)^n]}{mn\pi^2}.
$$

For the fundamental mode, the acceleration-form gain is $G=16/(\pi^2\bar\rho hR)$. The transcribed historical expression has numerator 4 under otherwise identical assumptions. Thus the independently derived gain is four times that expression, but the archived pressure definition and normalization are unresolved. The historical numerical forcing parameter is not replaced by a physical pressure. Substitution $q=hr$ with time in seconds gives $P_r=P$, $Q_r=h^2Q$, $F_r=F/h$, and scaled initial displacement and velocity. Numerical regression checks verify this transformation.

## Conservative and forced response

For zero forcing the mass-normalized conserved energy is

$$
H=\tfrac12\dot q^2+\tfrac12Pq^2+\tfrac14Qq^4.
$$

At amplitude $A$, substitution $q=A\sin\theta$ in the energy integral gives

$$
T(A)=4\int_0^{\pi/2}
[P+\tfrac12QA^2(1+\sin^2\theta)]^{-1/2}\,d\theta,\quad
\omega(A)=2\pi/T(A).
$$

The leading approximation $\omega/\sqrt P\simeq1+3QA^2/(8P)$ requires $QA^2/P\ll1$. At 20 mm the exact reduced-oscillator ratio is 1.1156876847, an 11.57% increase over the linear limit.

![Conservative frequency ratio from energy quadrature.](../results/figures/nonlinear_free_frequency.png){width=85%}

Three forced trajectories use $q(0)=0.02$ m, $\dot q(0)=0$, $F=5\times10^6$ m/s² and $\Omega=1500$ rad/s. DOP853 integrates 30 ms with 6001 samples; the first 8 ms is plotted. Repeat integration with relative/absolute tolerances $10^{-12}/10^{-13}$ checks the default $10^{-10}/10^{-12}$ calculation.

| Gradation | Sampled peak (mm) | Peak/$h$ | Max. displacement difference (m) |
|:--|--:|--:|--:|
| (0,0) | 110.722 | 2.768 | $2.1134\times10^{-10}$ |
| (1,0) | 125.201 | 3.130 | $1.4746\times10^{-10}$ |
| (1,1) | 149.170 | 3.729 | $1.7029\times10^{-9}$ |

![Reconstructed forced oscillator histories, first 8 ms.](../results/figures/nonlinear_transient_reconstruction.png){width=90%}

The peak displacements are several times the thickness. Agreement between time integrations establishes numerical accuracy for the stated oscillator only. It does not establish adequacy of the single transverse mode, the historical forcing definition or the physical plate approximation over this amplitude range.

# Spatially resolved variational nonlinear reduction

## Kinematics and membrane condensation

A distinct model retains $E(x,y),\rho(x,y)$ and prescribes the linear Ritz mode $\phi$ normalized to unity at the center. All four edges have $w=0$ and $u=v=0$. The in-plane interior displacements relax quasi-statically. There is no initial membrane stress, damping, imperfection, in-plane inertia or rotary inertia. The model contains one transverse mode and does not resolve nonlinear modal interaction. The importance of membrane restraints for nonlinear vibration is discussed in [7].

With $[u,v]^T=q^2\mathbf N\mathbf z$, define $\mathbf g=[\phi_{,x}^2/2,\phi_{,y}^2/2,\phi_{,x}\phi_{,y}]^T$ and the engineering-strain derivative matrix $\mathbf B$. The plane-stress membrane stiffness is

$$
\mathbf A=\frac{Eh}{1-\nu^2}
\begin{bmatrix}1&\nu&0\\\nu&1&0\\0&0&(1-\nu)/2\end{bmatrix}.
$$

The membrane strain is $q^2(\mathbf B\mathbf z+\mathbf g)$. Define

$$
\begin{aligned}
\mathbf K_m&=\int_\Omega\mathbf B^T\mathbf A\mathbf B\,d\Omega,\\
\mathbf f_m&=\int_\Omega\mathbf B^T\mathbf A\mathbf g\,d\Omega,\\
C_0&=\int_\Omega\mathbf g^T\mathbf A\mathbf g\,d\Omega .
\end{aligned}
$$

Minimization of $\tfrac12q^4(\mathbf z^T\mathbf K_m\mathbf z+2\mathbf z^T\mathbf f_m+C_0)$ gives

$$
\mathbf z_*=-\mathbf K_m^{-1}\mathbf f_m,\qquad
C=C_0-\mathbf f_m^T\mathbf K_m^{-1}\mathbf f_m,\qquad
U_m=\tfrac12Cq^4.
$$

The bending stiffness $K_b$ and mass $M$ are the quadratic forms from Section 4 evaluated for the center-normalized mode. Thus

$$
M\ddot q+K_bq+2Cq^3=p(t)\int_\Omega\phi\,d\Omega,\quad
P=K_b/M,\quad Q=2C/M.
$$

The independently derived homogeneous unrelaxed membrane coefficient for a fundamental sine is

$$
C_0=\frac{Ehab}{256(1-\nu^2)}
[9(k_x^4+k_y^4)+2k_x^2k_y^2].
$$

Numerical tests compare this energy expression, homogeneous mass, bending stiffness and pressure gain against the spatial quadrature implementation. Tests also cover positive relaxed energy, coordinate-exchange symmetry, thickness scaling and the linear frequency recovered from the Ritz shape.

## Spatial coefficients and convergence

The benchmark uses ten transverse sine functions per direction, eight in-plane functions per direction and per displacement component, and 48-point quadrature in each coordinate.

| Gradation | $f$ (Hz) | $Q$ ($10^9\,\mathrm{m}^{-2}\mathrm{s}^{-2}$) | $Q/P$ ($\mathrm{m}^{-2}$) | Relaxation (%) |
|:--|--:|--:|--:|--:|
| (0,0) | 594.18074 | 11.52876 | 827.153 | 29.42 |
| (1,0) | 477.31102 | 7.64476 | 849.965 | 28.90 |
| (1,1) | 402.57036 | 5.45674 | 852.884 | 28.78 |
| (1,5) | 334.65096 | 3.50175 | 792.030 | 32.48 |
| (5,1) | 334.65096 | 3.50175 | 792.030 | 32.48 |
| (5,5) | 316.53602 | 3.09578 | 782.644 | 29.96 |

Relaxation is $100(1-C/C_0)$. For (1,1), enrichment from one to eight in-plane terms per direction decreases $Q$ from $7.359684257\times10^9$ to $5.456737605\times10^9$ $\mathrm{m}^{-2}\mathrm{s}^{-2}$, a 25.86% reduction. The minimized energy decreases monotonically over this investigated sequence; arbitrary-gradation convergence is not established.

![Comparison of the spatial and historical area-averaged cubic-to-linear ratios.](../results/figures/nonlinear_spatial_gradation.png){width=90%}

![In-plane enrichment for the (1,1) spatial reduction.](../results/figures/nonlinear_inplane_convergence.png){width=90%}

The spatial model's ratio varies with gradation. The two reductions differ in material averaging, mode representation, rotary inertia and membrane restraints; this comparison does not isolate a single causal effect or constitute matched-model validation.

# Reproducibility and scientific conclusions

The numerical software includes the graded material law, symmetric linear Ritz matrices, nodal correlation, historical coefficient reconstruction, cubic oscillator and spatial membrane condensation. The Abaqus input generator assigns centroid properties, and the ODB exporter requires complete, unambiguous nodal U3 fields. Its data contract is tested using stand-in ODB objects; no new licensed solver execution is claimed.

The integrated qualification passed 168 regression tests and regenerated 26 output files (five result CSVs, ten PNG/SVG figure pairs and the spatial coefficient table). Eleven recorded source files were unchanged by SHA-256. A strict repeat reproduced 22 files byte-for-byte and four within the declared numerical criteria. After two additional comparison-rule regression tests, the 170-test suite passed and all 26 outputs were qualified: 20 byte-identical, five within numerical criteria and one SVG with negligible path-coordinate roundoff and an identical PNG counterpart. The run records are in the [integrated verification record](https://github.com/MehdiSoroush/bidirectional-fgm-plate-vibration/blob/main/docs/INTEGRATED_VERIFICATION.md).

Use Python 3.12.16 and the recorded constraints for numerical regeneration:

~~~bash
python -m pip install -c requirements-reproducibility.txt -e ".[test]"
python -m pytest -q
python scripts/run_ritz.py
python scripts/compare_fem.py --output results/abaqus_modal_comparison.csv
python scripts/make_figures.py
python scripts/reproduce_nonlinear_transients.py
python scripts/sweep_spatial_nonlinear.py
~~~

The main findings are the close agreement of enriched linear transverse modes with retained shell displacement fields; the independently checked algebraic invariance of the historical cubic-to-linear ratio; and the gradation-dependent spatial membrane reduction under immovable in-plane restraints. The two nonlinear formulations and their load conventions remain distinct. Independent recovery and re-execution of the original Mathematica derivations, matched-restraint nonlinear FE comparisons, additional modal and quadrature convergence studies, and physical or experimental validation remain outside the established evidence. The idealized material law is not experimentally calibrated.

# Research records and references

1. Soroush, M. Nonlinear vibration of bidirectionally functionally graded plates: analytical formulation, resonance calculations, and numerical responses. Unpublished research manuscript, 2018–2020.
2. Soroush, M. Symbolic derivation and numerical response notebooks for nonlinear graded-plate vibration. Mathematica research records, 2018–2020. Recorded notebook names: main_code_naderifar.nb, initil_def_test.nb, relations.nb, final_coeff.nb, finah_eq.nb, validate_linear.nb, validate_nonlinear.nb, time_response_numerical.nb. Native notebooks were not independently re-executed in the present qualification.
3. Soroush, M. Nonlinear Vibration of Bidirectionally Functionally Graded Plates. Independent technical research report, version 3.0, 27 October 2026. Archival PDF retained with the computational study.
4. Nayfeh, A. H., and Mook, D. T. *Nonlinear Oscillations*. Wiley, 1979.
5. Reddy, J. N. *Mechanics of Laminated Composite Plates and Shells: Theory and Analysis*. 2nd ed., CRC Press, 2004.
6. Allemang, R. J. The Modal Assurance Criterion—Twenty Years of Use and Abuse. *Sound and Vibration*, 37(8), 14–23, 2003.
7. Amabili, M. Nonlinear vibrations of rectangular plates with different boundary conditions: theory and experiments. *Computers & Structures*, 82, 2587–2605, 2004. https://doi.org/10.1016/j.compstruc.2004.03.077

**Computational records:** [Bidirectional FGM Plate Vibration](https://github.com/MehdiSoroush/bidirectional-fgm-plate-vibration), recorded Abaqus frequencies and nodal exports, Python numerical implementations, coefficient tables and regeneration evidence. Software version 0.2.0.
