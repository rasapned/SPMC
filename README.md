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

A list of all changes with respect to the legacy code (main e008655), including the reaction heats, is in `CHANGES_vs_legacy.md`.

## Seed estimate and Fe depletion

SPMC follows one particle, so the gas Fe pool (the `added_species` in `part_params.yaml`) is depleted with an estimate of the whole particle population. Both estimators follow the gas along the axis per unit mass, so thermal expansion is included, and they write `<case>_results/<case>-nuclest.csv`:

    # Start position index: <i>
    # method: ...
    x [m], N_seeds [1/m3], Fe_nucl [atoms/m3]

`Fe_nucl` is the Fe locked in the nuclei when they formed: ceil(g*) atoms per CNT nucleus, i+j atoms per FEi + FEj collision in the kinetic estimate. SPMC starts every particle with `particle.initial.n_Fe` atoms (Fe8), and CNT nuclei here hold only 2–3. With `estimator.cnt_seed: merge` (default) they count as Fe8 seeds that formed by merging, so the Fe is conserved: seeds = J·ceil(g*)/8. `grow` keeps one seed per nucleus and takes 8 Fe from the pool for each. `nucleus` counts one seed of ceil(g*) atoms, which leaves 8 − ceil(g*) Fe per seed unaccounted for in SPMC. SPMC removes

    Fe_depl = Fe_nucl + N_seeds * (n_Fe,particle - n_Fe,initial)

from the gas pool. The second term assumes every seed grows like the tracked particle. Old two-column files still work: each seed is taken to hold `n_Fe` initial atoms.

CNT treats a cluster of g atoms as a liquid droplet of volume g·v1, so the monomer volume is v1 = m_Fe/ρ_liquid. ρ_liquid is the O/Fe = 0 entry of `particle.material.rho_liquid`, 7000 kg/m³ by default. The kinetic estimator uses the same density for the seed size. It is not the transport (Lennard-Jones) diameter, which is a gas collision diameter. The original estimate used r1 = 1.6 Å, which corresponds to 5400 kg/m³; the liquid value gives about 7× more CNT seeds on the lean flame.

To use ember instead of Cantera for the gas phase:

    python SRC/gas2spmc.py <ember run>/profNow.h5 <mechanism of the run>.yaml <case>_results/<case>-cantera.csv

## Particle energy

The `energy` block of `part_params.yaml` selects how reactions heat the particle. If a key is missing, its legacy setting is used.

- `model: legacy` takes the heat from `Hr`, `Hr_surplus` and `energy_mode` of each collision, and `H_evap` for evaporation. These values were set one by one, so a closed cycle such as H2O oxidation followed by H2 reduction leaves +139 kJ/mol in the particle, although nothing changes in the gas.
- `model: thermo` derives every heat from enthalpies. The heat equals h(incident molecule) − h(gas products), minus the change of the particle formation enthalpy, all at T_p.
  - The gas enthalpies come from the mechanism. Each collision lists its `products`, and the elements are checked at start-up.
  - The particle formation enthalpy is per Fe atom, piecewise linear in O/Fe (`oxide_OFe`, `oxide_Hf`). The default table has dilute O up to O/Fe 0.25 at 3.39 eV per O vs ½O2 (DFT, O on Fe(110): Ossowski & Kiejna, Surf. Sci. 2015; Liu et al., PCCP 2015), then bulk FeO, Fe3O4 and Fe2O3 (JANAF). The particle is assumed liquid and well mixed, so the heats depend only on the overall O/Fe. An optional surface energy σ·area can be added (`surface_energy`).
  - O2 adsorbs dissociatively: both O atoms stay on the particle (`addO: 2`). With H2 reduction this closes the surface-catalysed 2H2 + O2 → 2H2O cycle, which heats the particle by the real reaction heat.
  - Any closed cycle releases exactly the heat of the net gas reaction. For example, O oxidation followed by H reduction gives O + H → OH, +443 kJ/mol.
  - Added and removed atoms keep their sensible energy.
  - Evaporation removes FeO(g) at T_p.
  - With `endothermic_barrier: true`, the energy barrier of an endothermic reaction is raised to its endothermicity (detailed balance). The test T_cur > T_a compares the sampled energy 1.5 k_B T_cur with 1.5 k_B T_a, so the effective T_a is at least −Q/(1.5 k_B). H reduction, H2 reduction and OH etching are endothermic for bulk iron oxide.
  - A reaction is rejected if the particle does not hold the energy it takes.
  - `phase_change` (optional, off by default) adds melting. The particle energy E = C·T + f·L_tot holds the molten fraction f: below C·T_m the particle is solid, while 0 < f < 1 it stays at T_m, above it is liquid. T_m and the heat of fusion are bulk values per Fe atom, interpolated in O/Fe (Fe 1811 K / 13.81 kJ/mol, FeO 1650 K / 24.06, Fe3O4 1870 K / 46.0 per Fe; Fe2O3 decomposes and takes the Fe3O4 values). Both scale with (1 − d0/d) for the particle diameter d, d0 = 0.6 nm by default (Pawlow/Gibbs–Thomson estimate for Fe 0.4–0.7 nm). Particles smaller than d0 have no transition. Cycles still close, because f follows from E. Below a few hundred atoms MD shows no sharp melting transition, so the size scaling is a rough approximation there.
- `accommodation: rotational` exchanges 2k (translation) plus k/2 per rotational degree of freedom per collision. The legacy `(4+shape)/2 k` gives 2.5k for linear and 3k for nonlinear molecules.
- `particle.material.C_p_mode: atom` gives every atom `c_atom` k_B (3: Dulong–Petit). Legacy `mass` uses C_p per kg, which gives O atoms about 6× too little heat capacity.
- `nucleation.pool_collisions: clusters` lets each FEk of the pool collide with its own mass and transport diameter, adding k Fe atoms. With `monomer` (legacy), the whole pool collides as Fe atoms.
- `particle.material.density_model: liquid` treats the particle as a well-mixed liquid. Its molar volume per Fe atom is interpolated in O/Fe between the liquid compounds of `rho_liquid` (Fe 7000, FeO 4600, Fe2O3 4200 kg/m³; the literature range for liquid Fe2O3 is 3800–4500). The same table gives the Fe and FeO liquids of the evaporation model and the Fe monomer of the seed estimators. Legacy `linear` goes from `rho_fe` to `rho_fe2o3` linearly in O/Fe, which gives about 6200 kg/m³ at O/Fe 1 instead of 4600.
- `evaporation.sampling: poisson` draws the number of evaporation events in a time step. Legacy `trunc` takes int(ndot·dt), which is almost always 0.

### Activation temperatures

Each reactive collision draws a molecule speed from a Maxwell–Boltzmann distribution at T_p and reacts if T_cur = m v²/(3 k_B) > T_a. This is a hard threshold on the energy of each collision. Averaged over collisions it behaves like an Arrhenius law with E_a ≈ R T_a: with T_a = 3000 K, 3 % of the candidate collisions react at 1000 K (Arrhenius exp(−T_a/T): 5 %).

### Evaporation

- `evaporation.model: hk` (Hertz–Knudsen) evaporates Fe(g) and FeO(g). The rates are weighted by the surface fraction of a well-mixed particle (1 − x and x, x = min(O/Fe, 1)).
  - p_sat comes from the Gibbs energy of the gas species of the mechanism minus that of the liquid (`hk.Fe`, `hk.FeO`: constant-C_p NASA7 coefficients from `Iron_elte_Syngas-newTransp.yaml`).
  - `kelvin_mode: tolman` uses the Tolman-corrected surface tension of Khrabry et al. (2025, Aerosol Sci. Technol. 59(6), 743–764) for Fe. FeO uses the classical Kelvin factor. `cap` uses the classical factor for both, at max(d_p, `d_min_kelvin`).
  - With `energy.model: thermo` the heat removed comes from the same particle enthalpy as all reactions, so evaporation and the matching sticking collision close a cycle.
- `evaporation.model: empirical` is the legacy Arrhenius fit for FeO (`A_evap`, `T_Aevap`, `relax`, `H_evap`).

### Other collisions

- FeO, FeOH and Fe(OH)2 (`FEO2H2`) stick to the particle, adding one Fe and one O (gas products: none, H, H2O). Every collision partner whose molecule carries Fe joins the gas Fe pool and is depleted with it.
- H surface recombination (`collision_type: recomb`): a fraction `share` = γ_H of the H collisions leaves as ½ H2 and heats the particle by the recombination heat. The H reduction entry then takes `share` 1 − γ_H. Products may be fractional (`'H2:0.5'`).

### Coagulation

`nucleation.coagulation.enabled: true` replaces the seed-count depletion with a one-way closure:
- The particle number per mass φ follows the seed estimate, minus coagulation dN/dt = −β N²/2. β is the free-molecular kernel for equal spheres at the tracked particle's size, times `enhancement`.
- The Fe in particles per mass ψ is the nucleated Fe plus φ times the net Fe gained by the tracked particle. The depletion is ψ·ρ.
- `mode: mean` lets the tracked particle take in βN/2·dt of itself per step (the expected size; Fe and O carried as fractions until whole). `mode: stochastic` doubles it at rate βN/2, which spreads the results widely between runs.
- With the thermo energy model, the formation enthalpy released on coalescence is added (zero for bulk enthalpies without surface energy).

## Requirements

- Python 3.x
- Cantera (for gas-phase chemistry)
- NumPy, SciPy, PyYAML
- Bash shell for scripts

## Contributing

Please create issues for bugs or feature requests. For contributions, create a pull request with a clear description of changes.

## License

[Add license information here]