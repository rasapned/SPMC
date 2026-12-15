# SPMC main

SPMC legacy code + 2026 Powder Technology paper extension: allows to artificially scale species concentration for sensitivity studies

## Description

This repository contains a variant of the SPMC (Single Particle Monte Carlo) code, specifically modified to allow artificial scaling of species concentrations. This is useful for sensitivity studies and analysis of combustion or chemical reaction models, particularly in the context of nanoparticle formation and growth in flames.

The code simulates the growth of single iron oxide particles through Monte Carlo methods, coupled with Cantera for gas-phase chemistry and flame structure.

## Features

- Monte Carlo simulation of particle growth
- Coupling with Cantera for detailed gas-phase kinetics
- Support for different nucleation modes (add/decomp)
- Evaporation and radiation models
- Output in CSV format for analysis

## Files

- `SRC/`: Source code directory
  - `nuclest.py`: Seed estimate from classical nucleation theory (`nucl_method cnt`)
  - `nuclkin.py`: Kinetic seed estimate from Fe cluster collisions, as in ember (`nucl_method kinetic`)
  - `nucl_common.py`: Shared input, Lagrangian integration and output of the two estimates
  - `gas2spmc.py`: Converts an ember profile (`profNow.h5`) into the flame CSV that SPMC reads
  - `SPMC-0D-main-200326.py`: Main SPMC 0D code
  - `runningAver.py`: Running average calculations
- `prerun.sh`: Runs the flame and nucleation estimation scripts
- `exe.sh`: SPMC execution (parallel)
- `L500_OHx25%.case`: Case file for main flame parameters (here: lean H2/O2/Ar, 500 ppm IPC impinging flame)
- `part_params.yaml`: Particle and Monte-Carlo parameters
- `flame.py`: Cantera flame simulation file 
- `Iron_elte_Syngas_FeTransp.yaml`: Chemistry mechanism, ELTE kinetics and thermo with the compact mechanism's Fe-species transport (as in ember). The raw ELTE file, `Iron_elte_Syngas-newTransp.yaml`, has oversized Fe-cluster diameters (Fe7 18 A instead of 5.08 A); it is kept to reproduce older results. SPMC takes the Fe collision radius from this file.
- `T_of_x-L500_OHx25%.csv`: Temperature profile data from OF 2D sim., fed to cantera (optional, depending of the cantera flame file)

## Installation

1. Ensure Python 3.x is installed.
2. Install required packages:
   ```bash
   pip install cantera numpy scipy pyyaml matplotlib h5py
   ```
3. Clone or download this repository.

## Usage

1. Adjust/replace your flame file acc. to your desired case. This file serves as a template.
2. Define the `<name>.case` file with basic flame parameters. The <name> of this file defines the whole simulation name. Set if any species should be artficially scaled. If flame requires some external data (T_of_x-)
3. Run `./prerun.sh` to execute your `flame.py` and the seed estimate set by `nucl_method` in the `.case` file (`cnt`: `nuclest.py`, `kinetic`: `nuclkin.py`; options in `nucleation.estimator` of `part_params.yaml`). This also creates <name>_results folder, where the results files (Cantera and nucleation estimation) are written. All case files are copied there. 
4. Define particle and Monte-Carlo parameters in `part_params.yaml`.
5. Specify number of cores in `exe.sh` for parallel runs.
6. Run `./exe.sh` to start (parallel) SPMC simulation(s). `Runningaverage.py` is run automatically afterwards. Results are written to the <name>_results folder.

## Seed estimate and Fe depletion

SPMC follows one particle, so the gas Fe pool (the `added_species` in `part_params.yaml`) is depleted with an estimate of the whole particle population. Both estimators follow the gas along the axis per unit mass, so thermal expansion is included, and they write `<case>_results/<case>-nuclest.csv`:

    # Start position index: <i>
    # method: ...
    x [m], N_seeds [1/m3], Fe_nucl [atoms/m3]

`Fe_nucl` is the Fe locked in the nuclei when they formed: ceil(g*) atoms per CNT nucleus, i+j atoms per FEi + FEj collision in the kinetic estimate. SPMC removes

    Fe_depl = Fe_nucl + N_seeds * (n_Fe,particle - n_Fe,initial)

from the gas pool. The second term assumes every seed grows like the tracked particle. Old two-column files still work: each seed is taken to hold `n_Fe` initial atoms.

To use ember instead of Cantera for the gas phase:

    python SRC/gas2spmc.py <ember run>/profNow.h5 <mechanism of the run>.yaml <case>_results/<case>-cantera.csv

## Requirements

- Python 3.x
- Cantera (for gas-phase chemistry)
- NumPy, SciPy, PyYAML
- Bash shell for scripts

## Contributing

Please create issues for bugs or feature requests. For contributions, create a pull request with a clear description of changes.

## License

[Add license information here]