# Perforated-plate benchmark: built-in Johnson–Cook vs VUMAT

This benchmark compares the Johnson–Cook material in [jc_vumat.f](../src/jc_vumat.f) with the built-in Johnson–Cook model in Abaqus/Explicit 2022 using nine plane-strain tensile plates.

Peak forces differed by less than **0.5%** in eight of the nine cases. In EFFMOD, the VUMAT peak force was 4.36% higher than the built-in reference, and its peak temperature was 331.37 K versus 342.84 K. In each fracture case, both models deleted the same **48** elements. The VUMAT damage energies were 2.09% to 7.93% lower than the built-in values.

## Model and cases

Each job contains nine independent copies of the same plate. They share no nodes, contact or loads with one another; each copy checks a material option.

| Setting | Value |
| --- | --- |
| Geometry | 12 × 6 mm plate, central hole radius 1 mm, thickness 1 mm |
| Discretization | 768 CPE4RT elements and 832 nodes per plate |
| Constraints | Left edge fixed in x; one left-edge node fixed in y; right edge displaced in x |
| Analysis | Coupled temperature–displacement, explicit, finite deformation |
| Loading | Stretch, hold, small unload, then stretch to fracture or a prescribed final displacement |
| Duration | PRELOAD: 165 µs; PULL: 135 µs |
| Thermal conditions | Initially 300 K, except HOT at 450 K; plastic heating; zero conductivity; no contact or friction |
| Execution | 5 CPUs, 10 domains, MPI, double precision for packager and analysis |

![Initial mesh and CROWN probe](figures/01_mesh.png)

The displacement passes through **0, 0.002, 0.160, 0.160 and 0.152 mm** at **0, 40, 120, 140 and 165 µs**, respectively. Smooth transitions then reach **0.480 mm** for the six plasticity cases or **1.600 mm** for the three damage cases at 300 µs.

| Case | Purpose | Change from FLOW |
| --- | --- | --- |
| FLOW | Plastic flow, unloading and reloading | Jaumann update, damage off |
| CZERO | Rate-independent plastic flow | Johnson–Cook rate coefficient C = 0 |
| FILTER | Strain-rate filtering | Filter time constant = 1 µs |
| GN | Objective-rate option | Green–Naghdi update in VUMAT |
| EFFMOD | Effective-modulus return | EFFMOD enabled in VUMAT |
| ISO | Suppress plastic heating | Inelastic heat fraction β = 0 |
| ENERGY | Damage with energy softening | Fracture energy Gf = 3 N/mm |
| DISP | Damage with displacement softening | Failure displacement = 0.018 mm |
| HOT | Elevated-temperature fracture | ENERGY starting at 450 K |

The synthetic material uses **E = 180,000 MPa**, **ν = 0.29** and Johnson–Cook parameters **A = 280 MPa, B = 320 MPa, n = 0.6, C = 0.018, m = 1.05**, with reference/melting temperatures of **300/1500 K**. Damage coefficients are **D1–D5 = 0.045, 0.09, 1.0, 0.012, 0.4**. The heat fraction is **0.85**, except in ISO. Full properties and filter settings are in the input files linked below.

**Comparison scope:** In the GN case, the VUMAT uses the Green–Naghdi rate and the built-in material uses the Jaumann rate. The EFFMOD case compares the VUMAT with effective-modulus return enabled against the baseline built-in material. The other seven cases use corresponding material settings. Abaqus documents the objective-rate and modulus interfaces in its [VUMAT reference](https://docs.software.vt.edu/abaqusv2026/English/SIMACAESUBRefMap/simasub-c-vumat.htm).

## Force and plastic flow

![Force–displacement comparison for all nine cases](figures/02_force.png)

Both models give an initial plate stiffness of approximately **85.15 kN/mm**. The grip force is the sum of `RF1` over the right edge, and the grip displacement is the mean `U1` on that edge. The fracture cases show force oscillations after separation.

| Case | Built-in peak (N) | VUMAT peak (N) | Peak difference (%) | Force NRMSE (%) |
| --- | ---: | ---: | ---: | ---: |
| FLOW | 1883.55 | 1876.63 | −0.367 | 0.214 |
| CZERO | 1700.43 | 1694.23 | −0.365 | 0.188 |
| FILTER | 1881.90 | 1875.33 | −0.349 | 0.230 |
| GN | 1883.40 | 1877.20 | −0.329 | 0.215 |
| EFFMOD | 1883.51 | 1965.62 | +4.359 | 2.702 |
| ISO | 1895.09 | 1887.23 | −0.415 | 0.244 |
| ENERGY | 1872.72 | 1873.11 | +0.021 | 1.930 |
| DISP | 1890.48 | 1891.30 | +0.043 | 0.898 |
| HOT | 1700.82 | 1700.64 | −0.011 | 1.602 |

Peak differences are relative to the built-in peak force. The force NRMSE is the root-mean-square difference over the full history divided by that same peak. We matched the curves by time because the plate passes through the same displacement during unloading and reloading. The NRMSE was below **0.25%** for FLOW, CZERO, FILTER and ISO and ranged from **0.90% to 1.93%** in the three fracture cases.

![CROWN stress and equivalent plastic strain](figures/03_local_flow.png)

The CROWN integration point, adjacent to the upper hole boundary, shows similar stress and accumulated plastic strain through loading, unloading and reloading. Removing rate hardening lowers the force; the FILTER case retains the overall response while smoothing its strain-rate input.

## Temperature and spatial fields

![Temperature rise in the surviving material](figures/04_temperature.png)

Temperature rise is the maximum over **currently active integration points**, relative to the initial temperature. A drop during fracture can therefore occur when the hottest element is deleted. ISO stays at **300 K** in both runs. HOT shows the combined effects of elevated initial temperature on plastic strength and damage.

| Case | Peak live temperature, built-in / VUMAT (K) | Final Mises-stress MAE (MPa) | Final temperature MAE (K) |
| --- | ---: | ---: | ---: |
| FLOW | 342.79 / 342.16 | 2.10 | 0.073 |
| CZERO | 339.87 / 339.59 | 1.45 | 0.032 |
| FILTER | 342.48 / 342.09 | 1.95 | 0.054 |
| GN | 342.81 / 342.14 | 1.98 | 0.071 |
| EFFMOD | 342.84 / 331.37 | 15.80 | 0.443 |
| ISO | 300.00 / 300.00 | 2.19 | 0.000 |
| ENERGY | 314.75 / 314.77 | 5.89 | 0.008 |
| DISP | 316.89 / 316.93 | 6.67 | 0.018 |
| HOT | 464.24 / 464.18 | 5.87 | 0.018 |

MAE is the initial-area-weighted mean absolute difference at 300 µs, restricted to elements active in both models. Peak temperatures cover the entire saved field history.

![Final FLOW stress, plastic strain and temperature fields](figures/06_flow_fields.png)

FLOW at **300 µs**, with built-in results above VUMAT results. Each column shares one color scale. Values are constant within each integration-point element; deformation is shown at **1× scale**, without nodal averaging. The concentration of stress, plastic strain and heat around the hole agrees spatially.

## Damage and element deletion

![Damage histories and deleted-element counts](figures/05_damage.png)

| Case | CROWN damage onset, built-in / VUMAT (µs) | CROWN D ≥ 0.99, built-in / VUMAT (µs) | Final deleted elements |
| --- | ---: | ---: | ---: |
| ENERGY | 84.521 / 84.429 | 179.673 / 179.666 | 48 / 48 |
| DISP | 84.427 / 84.348 | 185.039 / 185.301 | 48 / 48 |
| HOT | 86.181 / 85.854 | 184.647 / 184.200 | 48 / 48 |

Damage onset means the first positive CROWN damage value. The damage histories use every-increment output; deletion counts use the approximately 2 µs field frames. The onset differences are below **0.33 µs**, and the D ≥ 0.99 differences are below **0.45 µs**.

![Final fracture paths and damage](figures/07_fracture_fields.png)

At **300 µs**, both models had deleted the same 48 elements in each fracture case. The colors show damage in the surviving elements on a common scale. The openings above and below the hole show the fracture path at **1× deformation**. Deletion counts use `STATUS`. At CROWN, the final damage was approximately 0.99999 for the built-in material and 1 for the VUMAT.

## Plastic work, damage energy and heating

![Plastic work and damage-energy histories](figures/08_energy.png)

| Case | Plastic work, built-in / VUMAT (N·mm) | Damage energy, built-in / VUMAT (N·mm) | Damage-energy difference (%) |
| --- | ---: | ---: | ---: |
| ENERGY | 442.07 / 442.52 | 7.012 / 6.866 | −2.09 |
| DISP | 482.24 / 486.42 | 8.343 / 7.682 | −7.93 |
| HOT | 430.20 / 433.23 | 6.627 / 6.427 | −3.03 |

Both models report plastic work through ALLPD. The built-in material reports damage energy through ALLDMD. In the VUMAT runs, ALLDMD remained zero. We calculated VUMAT damage energy by summing SDV190 times the initial volume of each element, including deleted elements. In DISP, the VUMAT peak force was 0.043% higher and its damage energy was 7.93% lower than the built-in values. Abaqus defines the standard variables in its [energy-output documentation](https://docs.software.vt.edu/abaqusv2025/English/SIMACAEGSARefMap/simagsa-c-ovwoutput.htm).

![Global energy drift and generated heat](figures/10_balance.png)

The maximum global energy drift, **max|ETOTAL − ETOTAL₀| / max|ALLWK − ALLWK₀|**, is **0.1345%** for the built-in job and **0.1341%** for VUMAT. Heat is evaluated as **ALLIHE − ALLIHE₀**, removing the large initial thermal energy. For each plate, the final difference between this heat increase and **β × plastic work** is at most **0.0066 N·mm**.

## VUMAT material options

![Rate filtering, objective rate and EFFMOD response](figures/09_options.png)

All four panels show VUMAT results.

**FILTER and GN.** The 1 µs filter smooths the plastic strain rate at CROWN. At the DIAGONAL probe, the Green–Naghdi and Jaumann updates give similar shear-stress histories. The relative spin at this point is small under tensile loading.

**EFFMOD.** FLOW and EFFMOD use the same stress update. In EFFMOD, the VUMAT also returns the effective bulk and shear moduli to Abaqus. The EFFMOD plate reached **1965.62 N**, compared with **1883.51 N** for its built-in reference. At 300 µs, artificial energy accounted for **3.79%** of internal energy in VUMAT EFFMOD, **1.20%** in VUMAT FLOW and **1.54%** in the built-in reference.

**Material-point checks.** We evaluated the equations using state variables saved at five integration points per plate. For the rate filter, damage initiation, energy-based damage evolution and local work balance, the maximum relative or normalized residual was below **3 × 10⁻⁷**. For displacement-based damage, the maximum absolute residual was below **6 × 10⁻⁸**. The thermal volume change also agreed with the value calculated from the prescribed expansion coefficient.

## Mesh and time increment

All comparisons use the same mesh and the **1 ns** increment cap at which both jobs reached **300 µs**.

## Run the benchmark

Both jobs requested grip and energy histories every 0.5 µs, field output every 2 µs and CROWN damage every increment. We joined the two steps in total time and kept one sample at the step boundary.

From the `validation/` directory, run the [built-in input](plate_builtin_dt1ns.inp) and the [VUMAT input](plate_vumat_dt1ns.inp) with the following commands.

```sh
abaqus job=plate_builtin_dt1ns input=plate_builtin_dt1ns.inp double=both output_precision=full interactive
abaqus job=plate_vumat_dt1ns input=plate_vumat_dt1ns.inp user=../src/jc_vumat.f double=both output_precision=full interactive
```

Use the Abaqus launcher and MPI environment required by the local installation.

