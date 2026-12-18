# Changes with respect to the legacy code

Legacy is `main` at commit e008655 ("chore: update Readme"). The changes are on two branches:

- `nucleation-review` (afc435d): the seed estimate and the Fe depletion.
- `energy-consistency` (8adf7d6 plus the commit that adds this file): the particle energy, density, evaporation,
  extra collisions, coagulation, phase change, and the Fe8 seed counting.

Each new option has a switch in `part_params.yaml`. If a key is missing, the code falls back to the legacy behaviour,
so an old `part_params.yaml` reproduces the legacy results. The `part_params.yaml` in the repository sets the new
defaults listed below. The options are described in `README.md`. This file lists what changed, where, and why.

---

## 1. Seed estimate (prerun step)

### 1.1 Files

| file | legacy | now |
|---|---|---|
| `SRC/nuclest.py` | CNT estimate, all in one script | CNT method only; the shared parts moved to `nucl_common.py` |
| `SRC/nucl_common.py` | – | new: reads the flame CSV, integrates along the axis, finds the start index, writes the output file, plots |
| `SRC/nuclkin.py` | – | new: kinetic (collision) estimate from the FE..FE7 clusters, as ember `computeNucleationRates` |
| `SRC/nucl_compare.py` | – | new: runs all methods on one flame and plots them together |
| `SRC/gas2spmc.py` | – | new: converts an ember `profNow.h5` into the `<case>-cantera.csv` that SPMC reads |
| `prerun.sh` | always runs `nuclest.py` | runs the method named by `nucl_method cnt\|kinetic` in the `.case` file |
| `Iron_elte_Syngas_FeTransp.yaml` | – | ELTE mechanism with the compact mechanism's Fe-species transport (raw ELTE has Fe7 at 18 Å instead of 5.08 Å) |
| `L500_OHx25%.case` | raw ELTE yaml, `scaling_factor 0` (OH set to zero) | FeTransp yaml, `scaling_factor 1` (OH unscaled), `nucl_method cnt` |

### 1.2 CNT physics: kept

The self-consistent CNT form (Girshick–Chiu) is unchanged:

- S = n_mon/n_sat, with p_sat = 10^(11.353 − 19574/T) Pa;
- σ = 2.403 − 2.85·10⁻⁴ T N/m;
- θ = σ s₁/kT and g* = (2θ / 3 ln S)³;
- J = n_sat n_mon v₁ √(2σ/πm₁) exp(θ − 4θ³/27 ln²S);
- counted only where 1 < g* ≤ 50.

### 1.3 CNT: bugs fixed

| # | legacy | problem | now |
|---|---|---|---|
| 1 | `n_mon[i+1] -= J g* dt` | the removal is subtracted from the next *profile* value only, so earlier removals are lost and the pool never stays depleted | the removed Fe is integrated per unit mass and carried forward: n_pool(x) = n_profile(x) − (Σ removed/ρ)·ρ(x), clipped at 0 |
| 2 | seeds summed as a number density | dilatation is ignored: T rises 2–3× and ρ drops | seeds are integrated as N/ρ and converted back with the local ρ |
| 3 | p = 3000 Pa hard-coded | wrong for other pressures | p is read from the CSV `pressure` column |
| 4 | columns unpacked in file order | a CSV with a different column order swaps x, v, T and ρ silently | columns are read by name |
| 5 | `plt.show()` before `savefig` | blank PNG; the window blocks prerun.sh | `savefig` only (Agg backend) |
| 6 | grid-dependent early stop (3 falling points < 0.1 % of max) | the result depends on the grid | removed: the depletion switches J off by itself; the integration sub-steps when one step removes > 1 % of the pool |
| 7 | seed count J·g*/⌈g*⌉/8·dt | g*/⌈g*⌉ ≤ 1, so this counts fewer than 1/8 of the nuclei: the Fe8 normalisation is missing a factor ⌈g*⌉ (each Fe8 seed held about 16 Fe of depleted gas) | see 1.4 |

### 1.4 Seed counting (Fe8 normalisation)

SPMC starts every particle with `particle.initial.n_Fe` = 8 Fe atoms. In the region that matters, CNT nuclei hold
⌈g*⌉ = 2–3 Fe. There are three ways to count them (`nucleation.estimator.cnt_seed`):

| mode | seeds per J·dt | Fe removed per J·dt | comment |
|---|---|---|---|
| **merge** (default) | ⌈g*⌉/8 | ⌈g*⌉ | the small nuclei merge into Fe8 seeds, so Fe is conserved (the corrected legacy intent) |
| grow | 1 | 8 | each nucleus grows to Fe8 from the pool |
| nucleus | 1 | ⌈g*⌉ | the afc435d version: 8 − ⌈g*⌉ Fe per seed end up in SPMC particles without being removed from the gas |

Nuclei with ⌈g*⌉ ≥ 8 count as one seed of ⌈g*⌉ Fe in all modes.

### 1.5 CNT monomer size

The legacy value r₁ = 1.6 Å corresponds to a density of 5400 kg/m³. Now v₁ = m_Fe/ρ_liquid, with ρ_liquid at O/Fe 0
taken from `particle.material.rho_liquid` (7000 kg/m³), which gives r₁ = 1.468 Å. It is not the transport
(Lennard-Jones) diameter, which is a gas collision diameter. The same density is used by the kinetic estimate, the
Hertz–Knudsen Fe liquid and the particle.

### 1.6 Supersaturation

`cnt_supersat: sum` (default, as legacy) takes S from the whole pool Σk·X_FEk. `monomer` uses X_FE only. This option
shows the sensitivity: J changes by 10²–10⁴×.

### 1.7 Kinetic estimate (`nuclkin.py`, `nucl_method kinetic`)

- A seed forms when FEi + FEj collide with i + j ≥ `n_crit` (auto = 8):
  J_ij = (½)^δij π d_ij² √(8kT/πμ_ij) n_i n_j.
- d_i comes from the mechanism transport data (`diameters: mechanism`); the alternative is the bulk Fe density.
- `growth: true`: clusters also condense onto the existing seeds. This depletes the pool inside the estimator only.
- `kelvin: false`: optional Kelvin limit, as ember `kelvinLimit`.

### 1.8 Output file and how SPMC uses it

- File v2: `# Start position index`, `# method`, then the columns x, N_seeds, Fe_nucl (the Fe locked in nuclei when they
  formed). SPMC still reads old two-column files.

| | legacy | now |
|---|---|---|
| seeds at the particle position | `np.interp(t, f_time, ni_mono)`: the estimate is on the x grid but was interpolated in time | `np.interp(z, f_z_nucl, …)` |
| Fe removed from the gas | N·n_Fe,particle (every seed as large as the tracked particle, including the 8 initial atoms) | Fe_nucl + N·(n_Fe,particle − n_Fe,initial): the Fe in nuclei counted exactly, plus the growth of every seed (monodisperse) |
| which species is depleted | `s == 0` (only works because Fe is listed first) | the whole Fe pool (Fe, FE2..FE7, FeO, FeOH, Fe(OH)2, weighted by Fe content), by one common fraction |
| negative concentrations | possible when Fe_depl > n_Fe | clipped at 0 |
| initial T_p (`auto`) | gas T at the burner, `f_T[0]` | gas T at the start position |

### 1.9 Effect (lean flame, 15 mm)

| estimate | N (m⁻³) | Fe_nucl (m⁻³) |
|---|---|---|
| legacy r₁ 1.6 Å, nucleus counting | 3.6e18 | 7.7e18 |
| legacy counting formula (liquid r₁) | 2.8e18 | 4.5e19 (about 16 Fe per seed) |
| liquid r₁, nucleus | 2.4e19 | 4.8e19 |
| **liquid r₁, merge (default)** | **6.0e18** | **4.8e19** |
| liquid r₁, grow | 7.2e18 | 5.8e19 |
| kinetic | 4.4e18 | 4.0e19 |

With coagulation on (section 2.9), the final particle density is 3.0–3.4e17 m⁻³, almost independent of the seed number.

---

## 2. Main code (`SRC/SPMC-0D-main-200326.py`)

### 2.1 Particle energy: `energy.model`

**Legacy:** each collision adds a fixed `Hr` (J/mol), optionally modified by `energy_mode`:

- `surf_partner`: Hr, or **only** `Hr_surplus` when an O site is hit. This was a bug: it should be Hr + Hr_surplus.
- `pST_lin_interp`: Hr − O/(Fe+O)·Hr_surplus.
- Evaporation adds `H_evap` = −550 kJ/mol.

These values were set one by one, so closed cycles created or destroyed energy. For example, H2O oxidation followed by
H2 reduction leaves +139 kJ/mol in the particle, although nothing changes in the gas.

**Now:** `model: thermo` derives every heat from enthalpies at T_p:

  Q = h(incident) − Σ coef·h(gas products) − [H_f(particle after) − H_f(particle before)]

- The gas enthalpies come from the mechanism. Each collision entry lists its `products`, and the element balance is
  checked at start-up.
- H_f(particle) = n_Fe·f(O/Fe), piecewise linear:
  - O/Fe 0, 0.25, 1, 4/3, 1.5 → 0, −81.75, −272.04, −373.63, −412.75 kJ/mol per Fe;
  - 0–0.25 is dilute O at 3.39 eV per O (DFT: Ossowski 2015, Liu 2015); the rest is bulk FeO, Fe3O4 and Fe2O3 (JANAF).
- Update: E' = E + Q + (C' − C)·T_ref, i.e. C'(T' − T_ref) = C(T − T_ref) + Q. Added and removed atoms keep their
  sensible energy.
- **Every closed cycle releases exactly the gas-phase reaction heat.** For example, O oxidation followed by H reduction
  releases O + H → OH, +443 kJ/mol.
- **Endothermic barrier** (`endothermic_barrier: true`): detailed balance requires the collision energy to cover what the
  reaction takes, so T_a,eff = max(T_a, −Q/(1.5 k_B)). The test T_cur > T_a, with T_cur = m v²/3k_B, compares
  1.5 k_B T_cur with 1.5 k_B T_a, hence the 1.5.
- A reaction is rejected (and counted) if the particle does not hold the energy it takes.
- `model: legacy` is kept. Its yaml heats were repaired (section 3.2), and `surf_partner` now returns Hr + Hr_surplus.

### 2.2 Energy exchange in collisions: `energy.accommodation`

- legacy: (4 + shape)/2·k·(T_p − T_molecule): 2.5k for linear and 3k for nonlinear molecules, all at the sampled
  molecule temperature.
- `rotational` (default): 2k·(T_p − T_molecule) for translation (flux-weighted) plus k/2·(T_p − T_g) per rotational
  degree of freedom.

### 2.3 Heat capacity: `particle.material.C_p_mode`

- legacy `mass`: 400 J/kg/K (the yaml comment said "kJ/mol"). An O atom then gets about 6× less heat capacity than an Fe atom.
- `atom` (default): `c_atom` = 3 k_B per atom (Dulong–Petit), for Fe and O alike.

### 2.4 Particle density: `particle.material.density_model`

- legacy `linear`: 7800 → 5400 kg/m³, linear in O/Fe up to 1.5 (6200 at O/Fe 1).
- `liquid` (default): well-mixed liquid. The molar volume per Fe is interpolated between Fe(l) 7000, FeO(l) 4600 and
  Fe2O3(l) 4200 kg/m³ (literature 3800–4500), which makes particles 4–10 % larger.
- One function, `particle_density()`, replaces the five inline density formulas. The same table supplies the HK Fe/FeO
  liquids and the CNT/kinetic monomer.

### 2.5 Evaporation: `evaporation.model`

- legacy `empirical`: Arrhenius FeO loss with `int(ndot·dt)` events, which is almost always 0, so evaporation
  practically never fired. It also used −550 kJ/mol per FeO and a clamp T_p ≥ T_g.
  - Kept, with an option `sampling: poisson`.
- `hk` (default): Hertz–Knudsen evaporation of Fe(g) and FeO(g).
  - The two channels are weighted by the surface fraction (1 − x, x), with x = min(O/Fe, 1).
  - p_sat comes from G(gas, mechanism) − G(liquid, constant-C_p NASA7).
  - The Kelvin factor uses the Tolman-corrected surface tension for Fe (Khrabry et al. 2025, MD fit) and is classical
    for FeO. `kelvin_mode: cap` uses the classical factor for both, at max(d, 1 nm).
  - α = 1. The number of events per step is a Poisson draw. Evaporation runs only while n_Fe > 8.
  - The heat comes from the same enthalpies as the reactions, so evaporation and the reverse sticking collision close a
    cycle. There is no T clamp.

### 2.6 New collision partners

- **Fe clusters** (`nucleation.pool_collisions: clusters`, default). Legacy let the whole pool Σk·X_FEk collide as Fe
  atoms. Now each FEk (k = 2–7) collides with its own mass and transport diameter and adds k Fe atoms.
- **FeO, FeOH, Fe(OH)2 sticking**. Each adds 1 Fe + 1 O, with gas products none, H or H2O. These are the reverses of
  FeO evaporation and of the OH/H2O etching channels.
- **H surface recombination** (`collision_type: recomb`): H → ½ H2 with heat only and no composition change. The share
  of H collisions is γ_H, and the H reduction entry takes 1 − γ_H. It is off by default (γ_H = 0).
- `share`: the fraction of one species' collisions that a given entry handles. Products may be fractional (`'H2:0.5'`).

### 2.7 Phase change: `energy.phase_change` (optional, off)

- The enthalpy method: E = C·T + f·Λ.
  - Below C·T_m the particle is solid.
  - In between, T stays at T_m while melting.
  - Above C·T_m + Λ it is liquid.
- T_m and L are bulk values per Fe vs O/Fe: Fe 1811 K / 13.81 kJ/mol, FeO 1650 / 24.06, Fe3O4 1870 / 46.02
  (Fe2O3 takes the Fe3O4 values).
- Both scale with (1 − d0/d), with d0 = 0.6 nm. Particles with d ≤ d0 have no transition.
- Needs `energy.model: thermo`.
- On coagulation the molten fraction is carried over. The run prints the share of time spent solid, melting and liquid.

### 2.8 Other fixes

- `z_max` numeric: legacy never set `t_max`, so the run crashed at the end check. Now t_max = t(z_max).
- `gas.TP` and the per-species c_p were evaluated every step without being used. Removed (faster).
- The collision log has 15 columns: t, z, T_g, T_p (after event), d_p, m_p, O/Fe, n_ine, n_ell, n_coll, n_Fe, n_O,
  species, type, T_p before the event. Coagulation events are written as `PP cg`.

### 2.9 Coagulation closure: `nucleation.coagulation` (optional, off)

- This is a one-way, monodisperse closure. The seeds per mass φ follow the estimate, minus dN/dt = −βN²/2, with β the
  free-molecular kernel for equal spheres at the tracked size.
- The Fe in particles per mass is ψ = nucleated Fe + φ × the tracked particle's net growth. The depletion is ψ·ρ.
- `mode: mean`: the tracked particle takes in βN/2·dt of itself per step. `stochastic` doubles it at rate βN/2.
- With thermo, the formation enthalpy released on coalescence is added (zero without surface energy).

### 2.10 Unchanged

- Collision frequencies: free-molecular, Maxwell–Boltzmann at T_g.
- Molecule speed sampled at T_p for the reaction test.
- Site gate: random() < sc1 + sc2·r, with r = (O/Fe)/1.5.
- Radiation: −4πR² ε σ (T_p − T_g)⁵, ε = 4·10⁻⁸.
- Exit at n_Fe < 6 or t > t_max.

---

## 3. Reaction list and parameters (`part_params.yaml`)

### 3.1 Collision list

| # | reaction | type / site | T_a (K) legacy → now | gas products (thermo) | status |
|---|---|---|---|---|---|
| 1 | Fe + p → Fe·p | stick, any | 0 → 0 | – | kept |
| 2 | O2 + p → O₂·p | oxi, Fe sites (1 − r) | 1000 → 1000 | – | **legacy added 1 O (the other O vanished); now 2 O (dissociative)** |
| 3 | O + p → O·p | oxi, Fe sites | 0 → 0 | – | kept |
| 4 | H2O + p → O·p + H2 | oxi, Fe sites | 1300 → 1300 | H2 | kept |
| 5 | H2 + O·p → p + H2O | red, O sites (r) | 2000 → 2000 | H2O | kept |
| 6 | H + O·p → p + OH | red, O sites | 500 → 500 | OH | kept (`share` 1.0) |
| 7 | OH + Fe·p → p + FeOH | etch, Fe sites | 2200 → 2200 | FeOH | kept |
| 8 | H + p → p + ½H2 | recomb, any | – → 0 | ½H2 | new, γ_H = 0 (off) |
| 9 | FeO + p → FeO·p | stick, any | – → 0 | – | new |
| 10 | FeOH + p → FeO·p + H | stick, any | – → 0 | H | new |
| 11 | Fe(OH)2 + p → FeO·p + H2O | stick, any | – → 0 | H2O | new |
| 12 | FEk + p → Fe_k·p (k = 2–7) | stick, any | – → 0 | – | new (copies of entry 1) |
| 13 | Ar | elastic | – | – | kept |
| – | evaporation Fe(g), FeO(g) | HK | – | Fe, FeO | new model (legacy: empirical FeO) |

All activation temperatures are the legacy values. They have not been refitted yet.

### 3.2 Reaction heats (kJ/mol, positive heats the particle)

Values at 1500 K for a 10-Fe particle. Legacy: the legacy yaml with its `energy_mode` rules. Thermo: printed by SPMC at start-up.

| reaction | legacy, O/Fe 0 | legacy, O/Fe 1 | repaired yaml (legacy model) | **thermo, O/Fe 0** | **thermo, O/Fe 1** |
|---|---|---|---|---|---|
| Fe stick | 120 (Fe site) | 289 (O site: surplus only, bug) | 118 / 407 (Fe–Fe / Fe–O) | **444** | **462** |
| O2 | 160 | 16 (1 O added) | 818 → 658 (2 O) | **695** | **650** |
| O | 658 | 514 | 658 → 578 | **602** | **579** |
| H2O → H2 | 87 | 87 | 87 | **97** | **75** |
| H2 → H2O | 52 | 52 | 52 | – | **−24** |
| H → OH | 53 | 53 | 53 | – | **−85** |
| OH → FeOH | 157 | 157 | 157 | **−99** | **−66** (−159 at O/Fe 1.4) |
| H → ½H2 | – | – | 218 | **225** | **225** |
| FeO stick | – | – | 523 | **621** | **566** |
| FeOH → H | – | – | 160 | **257** | **202** |
| Fe(OH)2 → H2O | – | – | 183 | **303** | **248** |
| evaporation | −550 (FeO) | −550 | −550 | Fe −444 | FeO about −566 |

Notes:

- In thermo, Fe sticking releases the cohesive energy of Fe (about 4.3 eV). The legacy 118 kJ/mol was a single Fe–Fe bond.
- **H2 and H reduction and OH etching are endothermic in thermo.** Their effective barrier is −Q/(1.5R):
  - H2 1900 K, H 6800 K, OH 5300–12 800 K.
  - For OH etching at T_p = 2000 K, 4.7 % (O/Fe 1) and 0.025 % (O/Fe 1.4) of the collisions pass, times the Fe-site
    chance 0.33 and 0.07. Legacy: 35 %.
  - The O/Fe dependence is bulk thermochemistry:
    - 4FeO → Fe3O4 + Fe, ΔH ≈ −30 kJ, so removing an Fe from FeO helps;
    - 3Fe3O4 → 4Fe2O3 + Fe, ΔH ≈ +58 kJ, so removing one near Fe2O3 costs.
- In the legacy model, the cycles H2O ox + H2 red gave +139 kJ/mol. O + H gave 711 instead of the real 443.

### 3.3 Other parameter changes

| key | legacy | now (repository default) |
|---|---|---|
| `particle.material.C_p` | 400 "kJ/mol" | 400 J/kg/K (comment fixed; used only with C_p_mode mass) |
| `particle.material.C_p_mode`, `c_atom` | – | atom, 3 k_B |
| `particle.material.density_model`, `rho_liquid` | – | liquid; OFe [0, 1, 1.5], ρ [7000, 4600, 4200] |
| `nucleation.pool_collisions` | – | clusters |
| `nucleation.coagulation` | – | enabled false, enhancement 1, mode mean |
| `nucleation.estimator` | – | cnt_supersat sum, cnt_seed merge, n_crit auto, diameters mechanism, growth true, kelvin false |
| `evaporation.model`, `sampling`, `hk` | – | hk, α 1, Tolman (a −0.0021, b 5.46, 1600–2400 K), σ and NASA7 for Fe(l) and FeO(l) |
| `energy.*` | – | model thermo, accommodation rotational, T_ref 298.15, oxide table, surface_energy 0, endothermic_barrier true, phase_change off (d0 0.6 nm) |
| collision `products`, `share` | – | as in 3.1 |
| O2 `addO` | 1 | 2 |
| Hr / Hr_surplus (legacy model only) | Fe 120/289, O2 160/289, O 658/289 | Fe 118/289 (Hr + surplus 407), O2 818/266.7, O 658/133.3 |

---

## 4. Current results and open points

Settings of the runs below: lean 500 ppm flame, merge seeds, liquid density, coagulation on, 15 mm, 2 repeats each.
ΔT_p = T_p − T_g, time-averaged; this average reads 10–40 K high for growing particles.

| γ (H recombination) | T_a O2 / H2 (K) | ΔT_p 2–15 mm (K) | d at 15 mm (nm) | Fe at 15 mm |
|---|---|---|---|---|
| 0.2 | 1000 / 2000 | 393 | 2.68 | 330 |
| 0.3 | 1000 / 2000 | 513 | 3.09 | 499 |
| 0.4 | 2000 / 3000 | 527 | 2.87 | 400 |
| 0.4 | 1000 / 2000 | – | evaporates back to Fe8 | – |
| 0.5 | both pairs | – | evaporates back to Fe8 | – |

- **Particle temperature.** T_p levels off at 1950–2000 K because HK evaporation acts as a thermostat. That is about 100 K
  above the Drude/Triaud-Fe2O3 measurements and 250 K below Henning.
- **Gas temperature.** The model T_g is too cold near the burner (620 vs 942 K at 0.7 mm) and too hot downstream.
- **Volume fraction.** The measured volume fraction peaks at 6–7 mm and then falls. The model d³ keeps rising, and OH
  etching cannot remove the material (section 3.2).
- **Phase change.** With d0 0.4 nm it lowers ΔT_p in the first mm by 60–150 K. The effect on the final size is within the
  run-to-run spread (not settled).
- **Open points:**
  - add a model volume-fraction output;
  - check the radiation term ((T_p − T_g)⁵);
  - check the downstream radical profiles;
  - refit the activation temperatures.
