# MC-DWP

Physically informed Monte Carlo simulation and figure-reproduction code for
dual-wedge-prism (DWP) spectroscopic single-molecule localization microscopy
(sSMLM).

This repository accompanies:

> Yeo, W.-H., Sun, C. & Zhang, H. F. “Physically informed Monte Carlo
> simulation of dual-wedge prism-based spectroscopic single-molecule
> localization microscopy.” *Journal of Biomedical Optics* **29**(S1),
> S11502 (2024). [https://doi.org/10.1117/1.JBO.29.S1.S11502](https://doi.org/10.1117/1.JBO.29.S1.S11502)

## Repository contents

```text
.
|-- MC-DWP-branch/
|   |-- setup.m                 Project setup script
|   |-- bs_data.csv             Beam-splitter calibration data
|   |-- eff_data.csv            Optical-efficiency data
|   |-- grating_data.mat        Grating calibration data
|   `-- 260710_1/
|       |-- example.m           Monte Carlo simulation example
|       |-- ssmlm_sim.m         Main simulation function
|       |-- *.m                 Supporting simulation functions
|       `-- figs/               Figure-reproduction and analysis scripts
`-- utils/                      Shared plotting utilities
```

## Requirements

The current version was tested with MATLAB R2026a. The simulation uses:

- Curve Fitting Toolbox
- Statistics and Machine Learning Toolbox
- Parallel Computing Toolbox

The Fig. 1k demonstration itself does not run the Monte Carlo simulation, but
it uses the plotting utilities included in this repository.

## Quick start: Fig. 1k

Clone the repository and start MATLAB in the repository root:

```matlab
run(fullfile("MC-DWP-branch", "setup.m"));
Fig1k_v2;
```

`Fig1k_v2.m` generates three plots:

1. DWP deflection, `x_disp`, as a function of wavelength.
2. Normalized deflection corresponding to the trend shown in Fig. 1k.
3. Deflected wavelength, `lambda + x_disp`, compared with the unbiased line.

Together, these plots reproduce the calculation used for Fig. 1k and
illustrate its physical meaning: the DWP introduces a wavelength-dependent,
nonlinear spectral displacement.

The script is located at
`MC-DWP-branch/260710_1/figs/Fig1k_v2.m`.

## Running the Monte Carlo example

After running `setup.m`, open `MC-DWP-branch/260710_1/example.m` and run the
script. Results are written beneath the repository's ignored `results`
directory. The example defines the photon,
spectral, camera, spectrometer, microscope, and simulation parameters before
calling `ssmlm_sim`.

The random-number seed is passed explicitly to `ssmlm_sim` to support
repeatable runs. Runtime depends on the number of iterations and the available
parallel workers.

## Figure scripts

The `figs` directory contains scripts associated with Figs. 1, 3, 4, S1, and
S2. Figure 3 uses a three-stage workflow:

| Comparison | Simulation data | Analysis | Simulation-theory overlay |
| --- | --- | --- | --- |
| Figs. 3a and 3d: emitted-photon sweep | `Fig3ad_S1_v1.m` | `Fig3ad_S2_v2.m` | `Fig3ad_exp_eq_v1.m` |
| Figs. 3b and 3e: background-photon sweep | `Fig3be_S1_v1.m` | `Fig3be_S2_v2.m` | `Fig3be_exp_eq_v1.m` |
| Figs. 3c and 3f: spectral-peak sweep | `Fig3cf_S1_v1.m` | `Fig3cf_S2_v1.m` | `Fig3cf_exp_eq_v1.m` |

The `_S1` scripts run the Monte Carlo simulations and save their results. The
`_S2` scripts load those results and quantify localization and spectral
precision and bias. The `_exp_eq` scripts run the corresponding `_S2` analysis
and overlay the theoretical predictions as black dashed curves:

- `eq5_v1.m` evaluates Eq. (5), the theoretical localization precision.
- `eq6_v1.m` evaluates Eq. (6), the theoretical spectral precision and
  variance.

Run `setup.m` once after cloning the repository:

```matlab
run(fullfile("MC-DWP-branch", "setup.m"));
```

Then follow all three stages for the desired comparison.

### Reproducing Figs. 3a and 3d

```matlab
Fig3ad_S1_v1;       % 1. Generate the emitted-photon sweep data
Fig3ad_S2_v2;       % 2. Plot and quantify the simulation results
Fig3ad_exp_eq_v1;   % 3. Overlay Eqs. (5) and (6)
```

`Fig3ad_exp_eq_v1.m` reproduces the Fig. 3a localization-precision and Fig. 3d
spectral-precision comparisons by adding the theoretical predictions to the
simulation plots.

### Reproducing Figs. 3b and 3e

```matlab
Fig3be_S1_v1;       % 1. Generate the background-photon sweep data
Fig3be_S2_v2;       % 2. Plot and quantify the simulation results
Fig3be_exp_eq_v1;   % 3. Overlay Eqs. (5) and (6)
```

### Reproducing Figs. 3c and 3f

```matlab
Fig3cf_S1_v1;       % 1. Generate the spectral-peak sweep data
Fig3cf_S2_v1;       % 2. Plot and quantify the simulation results
Fig3cf_exp_eq_v1;   % 3. Overlay Eqs. (5) and (6)
```

The `_S1` simulations may take substantial time. Allow an `_S1` script to
finish before starting its `_S2` script. Each `_exp_eq` script overlays theory
onto the open `_S2` figures. If it is launched in a fresh MATLAB session, it
locates the repository and runs the corresponding `_S2` analysis automatically.

All simulation and analysis scripts use the repository-relative `results`
directory; no drive letter, username, or manual `addpath` configuration is
required. Parameters in every `_S2` and `_exp_eq` pair must remain consistent
with the corresponding `_S1` script.

## Input and output data

The CSV and MAT files in `MC-DWP-branch` are input calibration data used by the
simulation. Generated Monte Carlo results are not tracked by default because
they can be large; keep them in a local `data` or `results` directory.

## Authorship and contributions

- Wei-Hong Yeo developed the original MC-DWP simulation.
- Cheng Sun and Hao F. Zhang supervised the research described in the
  associated publication.
- Weiyan Zhou developed the figure-reproduction and physical-interpretation
  scripts and updated the simulation workflow and documentation.

Git history records the authorship of individual changes. Please use GitHub
issues for questions, bug reports, or proposed improvements.

## Citation

If this repository contributes to your work, please cite the associated paper:

```bibtex
@article{yeo2024mcdwp,
  author  = {Yeo, Wei-Hong and Sun, Cheng and Zhang, Hao F.},
  title   = {Physically informed Monte Carlo simulation of dual-wedge prism-based spectroscopic single-molecule localization microscopy},
  journal = {Journal of Biomedical Optics},
  volume  = {29},
  number  = {S1},
  pages   = {S11502},
  year    = {2024},
  doi     = {10.1117/1.JBO.29.S1.S11502}
}
```

## License

The existing MC-DWP project is distributed under the Creative Commons
Attribution-NonCommercial 4.0 International license (CC BY-NC 4.0). Consult the
repository owners before redistributing third-party calibration data or using
the software outside the scope permitted by that license.
