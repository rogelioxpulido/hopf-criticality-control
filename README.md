# Control of the Hopf Bifurcation and Its Criticality in a Class of Second-Order Mechanical Systems

This repository contains the code that reproduces the figures and Table 3 of the article

> M. A. Mata-González, N. R. Cazarez-Castro and J. R. Pulido-Luna, *Control of the Hopf Bifurcation and Its Criticality in a Class of Second-Order Mechanical Systems*, submitted to *Mathematics* (MDPI).

The article designs a feedback control law with a linear part, which induces a Hopf bifurcation with a prescribed frequency and direction of crossing, and a quadratic part, which assigns the criticality of the bifurcation. The result is applied to a mass–spring system with linear and cubic viscous damping,

$$\ddot{x}+\gamma x+\phi_1\dot{x}+\phi_3\dot{x}^3=u,$$

with the parameter values of Zhu and Lang (2022).

## Contents

| Path | Description |
|---|---|
| `src/style.jl` | Common appearance of the figures (colors, line widths, fonts, sizes). |
| `scripts/01_phase_portraits.jl` | Phase portraits of the closed loop for the three scenarios of the article (Figures 2–4). |
| `scripts/02_bifurcation_diagram.jl` | Predicted and simulated amplitude and period of the periodic orbits: bifurcation diagram (Figure 5) and Table 3. |
| `figures/schematic.tex` | TikZ source of the schematic of the mass–spring system (Figure 1). |
| `results/` | Output folder. The scripts write their figures and tables here. |
| `data/` | The tables produced by `scripts/02_bifurcation_diagram.jl` for the article: `table3.csv` (Table 3) and `bifurcation_sweep.csv` (the points of Figure 5). |

## Requirements

- Julia 1.10 or later.
- The packages listed in `Project.toml`: DynamicalSystems.jl, OrdinaryDiffEqVerner.jl, CairoMakie.jl, LaTeXStrings.jl, MathTeXEngine.jl and DelimitedFiles. The exact versions used for the article are fixed in `Manifest.toml`.
- For Figure 1 only: a LaTeX distribution with TikZ and the `mathpazo` package, and `pdftops` (Poppler) to convert the result to EPS.

## Usage

From the root of the repository, install the environment once:

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

Then generate Figures 2–4:

```bash
julia --project=. scripts/01_phase_portraits.jl
```

The script writes one EPS file per panel, `results/phase_<scenario>_<panel>.eps`, and an overview of all panels, `results/phase_overview.png`.

To generate Figure 5 and Table 3:

```bash
julia --project=. scripts/02_bifurcation_diagram.jl
```

For each scenario, the script measures the amplitude and the period of the periodic orbit for 15 values of |μ| up to 0.03, and for the values of Table 2. The unstable orbit is computed in reversed time. It writes `results/bifurcation_diagram.eps` (Figure 5), `results/table3.csv` (Table 3) and `results/bifurcation_sweep.csv` (all the points of the sweep). The run takes several minutes.

To generate Figure 1:

```bash
cd figures
pdflatex schematic.tex
pdftops -eps schematic.pdf schematic.eps
```

## Citation

If you use this code, please cite the article above. The archived versions of this repository are available at Zenodo, https://doi.org/10.5281/zenodo.24177692. Version 1.1.0 is the one used in the revised article.

## License

The code is released under the MIT License. See `LICENSE`.
