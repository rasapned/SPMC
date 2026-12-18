#!/usr/bin/env python3
"""Kinetic (collision) seed estimate from the Fe clusters of the gas mechanism.

The mechanism resolves the clusters FE..FE7 kinetically, so instead of CNT a seed forms
when two pool clusters collide and together hold at least n_crit Fe atoms, as in ember
(src/sourceSystem.cpp::computeNucleationRates):

    J_ij = (1/2)^delta_ij * pi d_ij^2 sqrt(8 kT / (pi mu_ij)) n_i n_j,   i + j >= n_crit
    d_ij = (d_i + d_j)/2,  n_i = X_i p/kT * f  (f: remaining fraction of the Fe pool)

Each event is one seed holding i + j Fe atoms.

Optional:
- growth: pool clusters also condense onto the existing seeds (free-molecular kernel,
  sticking probability 1, like the Fe 'stick' collision in SPMC). This only depletes the
  pool inside the estimator (it slows nucleation downstream); SPMC models the growth of
  the particle itself, so the output file holds only the Fe in nuclei.
- kelvin: J_ij x max(0, 1 - p_eq(i+j)/p_1), p_1 the FE monomer pressure, p_eq the
  equilibrium pressure over a bulk Fe nucleus of i+j atoms (as ember kelvinLimit, with
  the CNT p_sat and sigma correlations of nuclest.py).

Settings: nucleation.estimator in part_params.yaml (n_crit, diameters, growth, kelvin).
Cluster diameters: by default (diameters: mechanism) the transport diameters of the .case
yaml_file, the same values SPMC and ember use; d_ij = (d_i + d_j)/2 as in ember.

Usage: python SRC/nuclkin.py <case>.case    (reads <case>_results/<case>-cantera.csv and
part_params.yaml, writes <case>_results/<case>-nuclest.csv and nuclest_<case>.png)
"""
import sys

import numpy as np

import nucl_common as nc

v1_bulk = nc.m1_Fe / nc.rho_Fe          # volume of one Fe atom in liquid Fe (set_fe_density)


def set_fe_density(rho):
    global v1_bulk
    v1_bulk = nc.m1_Fe / rho


def bulk_diameter(n_atoms):
    return (6.0 * n_atoms * v1_bulk / nc.PI)**(1.0 / 3.0)


def cluster_diameters(pool, mode, mechanism=None):
    if mode == 'bulk':
        return np.array([bulk_diameter(k) for _, k in pool])
    if mode == 'mechanism':
        import cantera as ct
        gas = ct.Solution(mechanism)
        d = np.array([gas.species(name).transport.diameter for name, _ in pool])
        bulk = np.array([bulk_diameter(k) for _, k in pool])
        for (name, _), di, db in zip(pool, d, bulk):
            if di > 2 * db:
                print(f'WARNING: {mechanism}: {name} diameter {di*1e10:.2f} A is more than twice '
                      f'the bulk-Fe value {db*1e10:.2f} A (raw ELTE transport?)')
        return d
    raise ValueError(f"diameters must be 'bulk' or 'mechanism', not {mode!r}")


def kinetic_rates(fl, pool, d, n_crit, growth, kelvin):
    T, P = fl['T'], fl['pressure']
    ntot = P / (nc.k_B * T)
    size = np.array([k for _, k in pool], dtype=float)
    mass = size * nc.m1_Fe
    X = np.array([fl['X_' + name] for name, _ in pool])           # (n_species, n_points)
    names = [name for name, _ in pool]
    i_mono = names.index('FE') if 'FE' in names else None
    if kelvin and i_mono is None:
        raise ValueError('kelvin limit needs FE in the pool')

    # nucleating pairs a <= b with size_a + size_b >= n_crit
    A, B = zip(*[(a, b) for a in range(len(pool)) for b in range(a, len(pool))
                 if size[a] + size[b] >= n_crit]) if len(pool) else ((), ())
    A, B = np.array(A, dtype=int), np.array(B, dtype=int)
    if len(A) == 0:
        raise ValueError(f'no pair of pool clusters reaches n_crit = {n_crit} atoms')
    mu = mass[A] * mass[B] / (mass[A] + mass[B])
    pref = (nc.PI * (0.5 * (d[A] + d[B]))**2 * np.sqrt(8.0 * nc.k_B / (nc.PI * mu))
            * np.where(A == B, 0.5, 1.0))                           # x sqrt(T) n_a n_b
    n_event = size[A] + size[B]

    if kelvin:
        p_sat = 10**(11.353 - 19574.0 / T)                          # Pa
        sigma = 2.40328 - 2.85e-4 * T
        d_n = bulk_diameter(n_event)
        kel_exp = 4.0 * v1_bulk / (d_n * nc.k_B)                   # x sigma/T

    def rates(i, f, phi):
        n = X[:, i] * ntot[i] * f
        J = pref * np.sqrt(T[i]) * n[A] * n[B]
        if kelvin:
            p1 = n[i_mono] * nc.k_B * T[i]
            p_eq = p_sat[i] * np.exp(kel_exp * sigma[i] / T[i])
            J *= np.maximum(0.0, 1.0 - p_eq / p1) if p1 > 0 else 0.0
        J_N, J_Fe = J.sum(), (J * n_event).sum()
        out = dict(J_N=J_N, J_Fe=J_Fe,
                   nucleus_size=J_Fe / J_N if J_N > 0 else np.nan)
        if growth and phi['N'] > 0:
            N_p = phi['N'] * fl['density'][i]
            m_atoms = (phi['Fe_n'] + phi['Fe_g']) / phi['N']
            d_p, m_p = bulk_diameter(m_atoms), m_atoms * nc.m1_Fe
            mu_kp = mass * m_p / (mass + m_p)
            R = (nc.PI / 4 * (d_p + d)**2 * np.sqrt(8.0 * nc.k_B * T[i] / (nc.PI * mu_kp))
                 * N_p * n)
            out['R_grow'] = (R * size).sum()
            out['seed_size'] = m_atoms
        return out

    return rates


def main():
    case_file = sys.argv[1]
    case = nc.case_name(case_file)
    cv = nc.read_case(case_file)
    conf = nc.load_conf()
    est = nc.estimator_conf(conf)
    pool = nc.fe_pool(conf)
    set_fe_density(nc.liquid_fe_density(conf))
    d = cluster_diameters(pool, est['diameters'], cv.get('yaml_file'))

    fl = nc.load_flame(f'{case}_results/{case}-cantera.csv')
    rates = kinetic_rates(fl, pool, d, est['n_crit'], bool(est['growth']), bool(est['kelvin']))
    res = nc.integrate(fl, pool, rates)
    idx = nc.start_index(res['J_N'], float(cv.get('nucl_start_pos', 0.3)))
    x = fl['grid']

    tag = (f"kinetic (n_crit={est['n_crit']}, diameters={est['diameters']}, "
           f"growth={bool(est['growth'])}, kelvin={bool(est['kelvin'])})")
    nc.write_nuclest(f'{case}_results/{case}-nuclest.csv', x, res['N'], res['Fe_nucl'], idx, tag)
    panel4 = (('Mean seed size / Fe atoms', res['seed_size'], {}) if 'seed_size' in res else
              ('Mean nucleus size / Fe atoms', res['nucleus_size'], {}))
    nc.plot(f'{case}_results/nuclest_{case}.png', x, res, idx, f'{case}: {tag}', panel4=panel4)

    print(f"\n{tag}: start at {x[idx]*1e3:.3f} mm (index {idx}), "
          f"{float(cv.get('nucl_start_pos', 0.3))*100:.0f} % of max seed rate")
    print(f"  at the end: N = {res['N'][-1]:.3e} 1/m3, Fe in nuclei = {res['Fe_nucl'][-1]:.3e}, "
          f"condensed = {res['Fe_grow'][-1]:.3e} 1/m3, pool left {res['f_pool'][-1]*100:.1f} %\n")


if __name__ == '__main__':
    main()
