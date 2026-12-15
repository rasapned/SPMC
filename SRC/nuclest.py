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
Counted where S > 1 and 1 < g* <= 50: each nucleus is one seed with ceil(g*) Fe atoms.

Note: CNT assumes the subcritical clusters are in equilibrium with the monomer. Near the
burner g* is 1-3 atoms, where CNT is not valid; see SRC/nuclkin.py for the kinetic estimate.

Usage: python SRC/nuclest.py <case>.case    (reads <case>_results/<case>-cantera.csv and
part_params.yaml, writes <case>_results/<case>-nuclest.csv and nuclest_<case>.png)
"""
import sys

import numpy as np

import nucl_common as nc

# Fe cluster properties (unchanged from the original estimate)
r1 = 1.6e-10                    # molecule radius
m1 = nc.m1_Fe
v1 = 4 / 3 * nc.PI * r1**3
s1 = 4 * nc.PI * r1**2


def cnt_rates(fl, pool, supersat):
    T, P = fl['T'], fl['pressure']
    ntot = P / (nc.k_B * T)
    n_prof = nc.pool_profile(fl, pool)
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
        return dict(J_N=J, J_Fe=J * np.ceil(g), g_star=g, S=n_mon / n_sat[i])

    return rates


def main():
    case_file = sys.argv[1]
    case = nc.case_name(case_file)
    cv = nc.read_case(case_file)
    conf = nc.load_conf()
    est = nc.estimator_conf(conf)
    pool = nc.fe_pool(conf)
    supersat = est['cnt_supersat']
    if supersat not in ('sum', 'monomer'):
        raise ValueError(f"cnt_supersat must be 'sum' or 'monomer', not {supersat!r}")

    fl = nc.load_flame(f'{case}_results/{case}-cantera.csv')
    res = nc.integrate(fl, pool, cnt_rates(fl, pool, supersat))
    idx = nc.start_index(res['J_N'], float(cv.get('nucl_start_pos', 0.3)))
    x = fl['grid']

    nc.write_nuclest(f'{case}_results/{case}-nuclest.csv', x, res['N'], res['Fe_nucl'], idx,
                     f'cnt (S from {supersat})')
    nc.plot(f'{case}_results/nuclest_{case}.png', x, res, idx, f'{case}: CNT, S from {supersat}',
            panel4=('Critical cluster size g* / - (where counted)',
                    np.where(res['J_N'] > 0, res['g_star'], np.nan), {}))

    k = np.argmax(res['n_prof'])
    print(f"\nCNT (S from {supersat}): start at {x[idx]*1e3:.3f} mm (index {idx}), "
          f"{float(cv.get('nucl_start_pos', 0.3))*100:.0f} % of max seed rate")
    print(f"  at the end: N = {res['N'][-1]:.3e} 1/m3, Fe in nuclei = {res['Fe_nucl'][-1]:.3e} 1/m3 "
          f"({res['Fe_nucl'][-1]/res['n_prof'][k]*100:.1f} % of the max. profile pool, "
          f"{res['n_prof'][k]:.3e} 1/m3 at {x[k]*1e3:.2f} mm), pool left {res['f_pool'][-1]*100:.1f} %\n")


if __name__ == '__main__':
    main()
