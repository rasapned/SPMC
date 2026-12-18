#!/usr/bin/env python3
"""Seed estimate from classical nucleation theory (self-consistent CNT, Girshick & Chiu).

Necessary for the one-way coupling: IPC is added in small quantities, so the particles
deplete the gas Fe pool and can't grow infinitely. A single particle simulation can't know
how many particles share the pool, so it is estimated here.

Along the axis (per unit mass, see nucl_common.py):
    S   = n_mon / n_sat,  n_sat from p_sat = 10^(11.353 - 19574/T) Pa
    n_mon = depleted Fe pool (cnt_supersat: sum, the Fe atoms of FE..FE7)
            or depleted X_FE*p/kT (cnt_supersat: monomer)
    theta = sigma*s1/kT,  g* = (2 theta / 3 ln S)^3
    J   = n_sat n_mon v1 sqrt(2 sigma/(pi m1)) exp(theta - 4 theta^3 / (27 ln^2 S))
Counted where S > 1 and 1 < g* <= 50. A nucleus holds ceil(g*) Fe atoms; SPMC starts every particle
with n_seed = particle.initial.n_Fe atoms (Fe8), so nuclei smaller than that are counted as Fe8 seeds
(nucleation.estimator.cnt_seed):
    merge   (default) the small nuclei reach n_seed by merging with each other: Fe conserved,
            seeds = J ceil(g*)/n_seed, Fe = J ceil(g*)
    grow    each nucleus grows to n_seed by taking up pool Fe: seeds = J, Fe = J n_seed
    nucleus one seed per nucleus with ceil(g*) Fe (inconsistent with SPMC's n_seed start: the
            particles hold n_seed - ceil(g*) more Fe per seed than was removed from the gas)
Nuclei with ceil(g*) >= n_seed are one seed with ceil(g*) Fe in all modes.

Note: CNT assumes the subcritical clusters are in equilibrium with the monomer. Near the
burner g* is 1-3 atoms, where CNT is not valid; see SRC/nuclkin.py for the kinetic estimate.

Usage: python SRC/nuclest.py <case>.case    (reads <case>_results/<case>-cantera.csv and
part_params.yaml, writes <case>_results/<case>-nuclest.csv and nuclest_<case>.png)
"""
import sys

import numpy as np

import nucl_common as nc

# Fe monomer in the condensed phase (capillarity approximation: a g-atom cluster is a liquid
# droplet of volume g*v1 and area s1*g^(2/3)). v1 = m1/rho_liquid, with the liquid Fe density of
# SPMC (particle.material.rho_liquid at O/Fe 0 in part_params.yaml, default 7000 kg/m3), so CNT,
# Hertz-Knudsen and the particle use the same liquid. (The original estimate used r1 = 1.6 A, i.e. 5400 kg/m3.)
# Not the transport (Lennard-Jones) diameter: that is a gas collision diameter.
m1 = nc.m1_Fe


def set_liquid_density(rho_l):
    global r1, v1, s1
    v1 = m1 / rho_l
    r1 = (3.0 * v1 / (4.0 * nc.PI))**(1.0 / 3.0)
    s1 = 4 * nc.PI * r1**2


set_liquid_density(7000.0)      # default; main() sets the value of part_params.yaml


def liquid_density(conf):
    return nc.liquid_fe_density(conf)


SEED_MODES = ('merge', 'grow', 'nucleus')


def cnt_rates(fl, pool, supersat, seed='merge', n_seed=8):
    T, P = fl['T'], fl['pressure']          # read temperature, pressure
    ntot = P / (nc.k_B * T)                 # Total number of all gas molecules 
    n_prof = nc.pool_profile(fl, pool)      # 
    n_fe1 = fl['X_FE'] * ntot
    n_sat = 10**(11.353 - 19574.0 / T) / (nc.k_B * T)
    sigma = 2.40328 - 2.85e-4 * T                       # surface tension of Fe, N/m
    theta = sigma * s1 / (nc.k_B * T)

    def rates(i, f, phi):
        n_mon = f * (n_prof[i] if supersat == 'sum' else n_fe1[i])
        if n_mon <= n_sat[i]:
            return dict(J_N=0.0, J_Fe=0.0, g_star=np.nan, S=n_mon / n_sat[i])
        lnS = np.log(n_mon / n_sat[i])
        g = (2.0 * theta[i] / (3.0 * lnS))**3
        if not (1.0 < g <= 50.0):
            return dict(J_N=0.0, J_Fe=0.0, g_star=g, S=n_mon / n_sat[i])
        J = (n_sat[i] * n_mon * v1 * np.sqrt(2.0 * sigma[i] / (nc.PI * m1))
             * np.exp(theta[i] - 4.0 * theta[i]**3 / (27.0 * lnS**2)))
        gc = np.ceil(g)                                 # Fe atoms in a nucleus
        if seed == 'merge' and gc < n_seed:             # small nuclei merge into Fe_n_seed seeds
            return dict(J_N=J * gc / n_seed, J_Fe=J * gc, g_star=g, S=n_mon / n_sat[i])
        if seed == 'grow' and gc < n_seed:              # each nucleus grows to n_seed from the pool
            return dict(J_N=J, J_Fe=J * n_seed, g_star=g, S=n_mon / n_sat[i])
        return dict(J_N=J, J_Fe=J * gc, g_star=g, S=n_mon / n_sat[i])

    return rates


def main():
    case_file = sys.argv[1]
    case = nc.case_name(case_file)
    cv = nc.read_case(case_file)
    conf = nc.load_conf()
    est = nc.estimator_conf(conf)
    pool = nc.fe_pool(conf)
    rho_l = liquid_density(conf)
    set_liquid_density(rho_l)
    print(f"CNT monomer: liquid Fe density {rho_l:.0f} kg/m3 -> r1 = {r1*1e10:.3f} A")
    supersat = est['cnt_supersat']
    if supersat not in ('sum', 'monomer'):
        raise ValueError(f"cnt_supersat must be 'sum' or 'monomer', not {supersat!r}")
    seed, n_seed = est['cnt_seed'], int(conf['particle']['initial']['n_Fe'])
    if seed not in SEED_MODES:
        raise ValueError(f"cnt_seed must be one of {SEED_MODES}, not {seed!r}")
    tag = f'cnt (S from {supersat}, seeds {seed} to Fe{n_seed})'

    fl = nc.load_flame(f'{case}_results/{case}-cantera.csv')
    res = nc.integrate(fl, pool, cnt_rates(fl, pool, supersat, seed, n_seed))
    idx = nc.start_index(res['J_N'], float(cv.get('nucl_start_pos', 0.3)))
    x = fl['grid']

    nc.write_nuclest(f'{case}_results/{case}-nuclest.csv', x, res['N'], res['Fe_nucl'], idx, tag)
    nc.plot(f'{case}_results/nuclest_{case}.png', x, res, idx, f'{case}: {tag}',
            panel4=('Critical cluster size g* / - (where counted)',
                    np.where(res['J_N'] > 0, res['g_star'], np.nan), {}))

    k = np.argmax(res['n_prof'])
    print(f"\n{tag}: start at {x[idx]*1e3:.3f} mm (index {idx}), "
          f"{float(cv.get('nucl_start_pos', 0.3))*100:.0f} % of max seed rate")
    print(f"  at the end: N = {res['N'][-1]:.3e} 1/m3, Fe in nuclei = {res['Fe_nucl'][-1]:.3e} 1/m3 "
          f"({res['Fe_nucl'][-1]/res['n_prof'][k]*100:.1f} % of the max. profile pool, "
          f"{res['n_prof'][k]:.3e} 1/m3 at {x[k]*1e3:.2f} mm), pool left {res['f_pool'][-1]*100:.1f} %\n")


if __name__ == '__main__':
    main()
