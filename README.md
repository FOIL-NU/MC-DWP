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
S2. Scripts whose names end in `_S1` run simulations and save results. Scripts
whose names end in `_S2` load saved results and generate the corresponding
analysis plots. Both stages use the repository-relative `results` directory,
so no machine-specific path configuration is required.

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
