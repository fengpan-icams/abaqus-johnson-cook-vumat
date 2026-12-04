# Johnson–Cook VUMAT

This Fortran user material implements Johnson–Cook plasticity and progressive damage for plane-strain solids in Abaqus/Explicit 2022. It uses the temperature supplied by Abaqus to update material strength and returns plastic work for heat generation. Each material can use a fracture energy or a failure displacement to control softening.

## Use with an existing Abaqus model

1. Configure Abaqus/Explicit 2022 with a compatible Fortran compiler. In **Job → General → User subroutine file**, select [jc_vumat.f](src/jc_vumat.f). It contains both `VUMAT` and `VEXTERNALDB`. Select double precision for the analysis and packager (`double=both`).
2. For coupled analyses, use plane-strain temperature–displacement elements such as **CPE4RT** and a **Dynamic, Temp-disp, Explicit** step. Specify the initial temperature in kelvin.
3. Under **User Material → Mechanical**, enter the **26 constants** in the order given in the material guide. Allocate **220 state variables** under **Depvar**, set the deletion variable to **41**, and enable element deletion in the section controls. For the Jaumann update, set constant 26 to 1. Leave **EFFMOD** off for the baseline setup. [Material card and parameter definitions](docs/material-guide.md)
4. Set density, thermal properties and the inelastic heat fraction in Abaqus. Use the same unscaled physical density in the Density entry and in material constant 25.

For an input deck named `model.inp` in the repository root, run

```sh
abaqus job=model input=model.inp user=src/jc_vumat.f double=both
```

## Model scope

- **Kinematics.** Plane strain with `F33 = 1` and positive volume ratio. Start from a stress-free reference state with `J = 1`.
- **Material response.** Solid-state temperatures satisfy `0 < T < Tm`. The hardening exponent satisfies `0 < n ≤ 1`. The source supports Green–Naghdi and Jaumann stress rates.
- **Damage.** Choose plasticity alone, linear softening by failure displacement, or incremental softening by fracture energy. The initial characteristic element length converts post-initiation plastic strain into displacement.

## Validation

The [perforated-plate benchmark](validation/README.md) contains the built-in and VUMAT input files, run commands and comparison figures.

## Authors and citation

**Feng Pan, Alexander Hartmaier**  
ICAMS, Ruhr-Universität Bochum

Use **Cite this repository** on GitHub to copy the software citation. [Citation metadata](CITATION.cff)

## License

The Fortran source in `src/jc_vumat.f` is distributed without warranty under the [GNU General Public License, version 3 or later](LICENSE).

This README, the material guide in `docs/`, and the input files, report and figures in `validation/` are licensed under the [Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International License](LICENSES/CC-BY-NC-SA-4.0.txt).

© 2026 by Authors, ICAMS/Ruhr University Bochum, Germany
