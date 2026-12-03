# Material card and output variables

## Example material

Select [jc_vumat.f](../src/jc_vumat.f) as the user subroutine for the Abaqus/Explicit job. The material card below comes from the ENERGY case in the [perforated-plate benchmark](../validation/README.md). It uses N, mm, s, tonne and K, with stress in MPa, fracture energy in N/mm and density in tonne/mm³.

```text
*Material, name=M_ENERGY
*Density
7.5e-9
*Specific Heat
5.e8
*Conductivity
0.
*Expansion, zero=300.
1.1e-5
*Inelastic Heat Fraction
0.85
*Depvar, delete=41
220,
*User Material, constants=26
180000.0, 0.29, 280.0, 320.0, 0.6, 0.018, 1.0, 1.05
1500.0, 300.0, 0.045, 0.09, 1.0, 0.012, 0.4, 2.0
2, 3.0, 0, 3, 0.9, 0, 0, 0
7.5e-09, 1
```

To assign a different fracture energy to another region, define a separate material with damage mode 2, set constant 18 to that region's fracture energy and assign the material through its section.

## User Material constants

| Position | Quantity, in input order | Meaning and allowed values |
|---|---|---|
| 1–2 | `E`, `ν` | Young's modulus and Poisson's ratio. `E > 0` and `−1 < ν < 0.5`. |
| 3–5 | `A`, `B`, `n` | Initial strength, hardening coefficient and exponent in `A + B pⁿ`, where `p` is the equivalent plastic strain. `A > 0`, `B ≥ 0`, `0 < n ≤ 1`. |
| 6–7 | `C`, flow reference rate | Rate sensitivity and its reference plastic strain rate (s⁻¹). `C ≥ 0` and the reference rate is positive. |
| 8–10 | `m`, `Tm`, `Tref` | Thermal-softening exponent, melting temperature and reference temperature. `m > 0` and `Tm > Tref > 0` in kelvin. |
| 11–15 | `D1`, `D2`, `D3`, `D4`, `D5` | Damage-initiation coefficients. The triaxiality term is `D1 + D2 exp(−D3 η)`, with tension-positive mean stress in `η`. `D4` uses the current unfiltered plastic strain rate. `D5` governs temperature dependence. Each initiation factor must stay positive and finite along the loading path. |
| 16 | Damage reference rate | Positive strain rate (s⁻¹) used for damage initiation, independent of constant 7. |
| 17–18 | Damage mode, evolution parameter | Set both to 0 for plasticity alone. Mode 1 takes a positive failure displacement `uf` (mm). Mode 2 takes a positive fracture energy `Gf` (N/mm). |
| 19 | Reserved | Enter 0. Set the heat fraction using the Abaqus material keyword shown above. |
| 20–22 | Flow-rate filter mode, weight `w`, time constant `μ` | Mode 3 uses the weight in 21 (`0 < w ≤ 1`) and requires 22 = 0. Mode 2 computes `w = Δt/(μ + Δt)` using 22 (`μ ≥ 0`, in seconds). Enter 1 in 21 as a valid placeholder for mode 2. |
| 23–24 | Reserved flags | Enter 0 for both. |
| 25 | `ρ₀` | Positive initial physical density. Use the same value as in `*Density`, including when the analysis uses mass scaling. |
| 26 | Objective stress rate | 0 selects Green–Naghdi. 1 selects Jaumann, as in the example. A 25-constant card defaults to Green–Naghdi. |

In this example, constant 21 gives the current plastic strain rate a weight of 0.9 in the flow calculation. Abaqus converts 85% of the damage-degraded plastic work into heat, as specified by `*Inelastic Heat Fraction`. The VUMAT records damage-release energy in `SDV190`.

## Reading the output database

Allocate all 220 SDVs. For routine output, select the fields needed for the quantities below.

| Quantity | Output | Interpretation |
|---|---|---|
| Stress and temperature | `S`, `TEMP`, `NT` | Returned Cauchy stress, element temperature and nodal temperature, respectively. |
| Plastic flow | `SDV7`, `SDV16`, `SDV57` | Accumulated equivalent plastic strain, raw rate for the full trial increment and stored filtered flow rate. |
| Damage initiation | `SDV25`, `SDV29` | Accumulated initiation index and onset flag. The flag switches to 1 at onset. |
| Softening and deletion | `SDV36`, `SDV41`, `STATUS` | Scalar damage, material-point activity (1 active, 0 deleted) and element status. |
| Energy | `SDV137`, `SDV190` | Cumulative plastic work and damage dissipation per initial volume. To obtain totals, multiply each value by its initial integration-point volume and sum, including the last cumulative values of deleted points. |

[Back to setup instructions](../README.md)
