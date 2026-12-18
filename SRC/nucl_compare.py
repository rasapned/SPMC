#!/usr/bin/env python3
"""Plot the seed estimates of all methods for one flame, for visual comparison.

Runs, on the same flame CSV, CNT (S from the Fe pool and from FE only) and the kinetic
estimate (with and without condensation onto the seeds); optionally adds old nuclest.csv
files (e.g. from the original nuclest.py) for reference.

Usage:
    python SRC/nucl_compare.py <flame.csv> [--old label=file.csv ...] [--out fig.png]
                               [--xmax 15] [--title text] [--mechanism mech.yaml]
The Fe pool and n_crit come from part_params.yaml in the working directory, if there is
one (else FE..FE7 and 8).
"""
import argparse
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

import nucl_common as nc
import nuclest
import nuclkin


def run_methods(fl, pool, n_crit, diameters, mechanism, n_seed=8):
    d = nuclkin.cluster_diameters(pool, diameters, mechanism)
    methods = {
        'CNT, S from pool (default)': nuclest.cnt_rates(fl, pool, 'sum', 'merge', n_seed),
        'CNT, S from FE only': nuclest.cnt_rates(fl, pool, 'monomer', 'merge', n_seed),
        'kinetic, with condensation (default)': nuclkin.kinetic_rates(fl, pool, d, n_crit, True, False),
        'kinetic, no condensation': nuclkin.kinetic_rates(fl, pool, d, n_crit, False, False),
    }
    return {name: nc.integrate(fl, pool, r) for name, r in methods.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('flame', help='flame CSV (<case>-cantera.csv)')
    ap.add_argument('--old', nargs='*', default=[], metavar='LABEL=FILE',
                    help='existing nuclest.csv files to overlay (2 columns: Fe_nucl = 8 N)')
    ap.add_argument('--out', default=None, help='output PNG (default: next to the flame CSV)')
    ap.add_argument('--xmax', type=float, default=15.0, help='x range [mm] (default 15)')
    ap.add_argument('--title', default=None)
    ap.add_argument('--mechanism', default=os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                        '..', 'Iron_elte_Syngas_FeTransp.yaml'),
                    help='mechanism for the kinetic cluster diameters (default: the repo ELTE FeTransp)')
    args = ap.parse_args()

    if os.path.exists('part_params.yaml'):
        conf = nc.load_conf()
        est = nc.estimator_conf(conf)
        pool, n_crit, diameters = nc.fe_pool(conf), est['n_crit'], est['diameters']
        n_seed = int(conf['particle']['initial']['n_Fe'])
        nuclest.set_liquid_density(nc.liquid_fe_density(conf))
        nuclkin.set_fe_density(nc.liquid_fe_density(conf))
    else:
        pool, n_crit, diameters = list(nc.DEFAULT_POOL), 8, 'mechanism'
        n_seed = 8
    fl = nc.load_flame(args.flame)
    x, xm = fl['grid'], fl['grid'] * 1e3
    res = run_methods(fl, pool, n_crit, diameters, args.mechanism, n_seed)
    print(f'kinetic cluster diameters: {diameters}' + (f' ({args.mechanism})' if diameters == 'mechanism' else ''))
    n_prof = nc.pool_profile(fl, pool)

    fig, ax = plt.subplots(2, 3, figsize=(19, 10.5), dpi=100)
    a = ax.flatten()
    colours = ['tab:blue', 'tab:cyan', 'tab:red', 'tab:orange']
    pos = lambda y: np.where(y > 0, y, np.nan)

    a[3].plot(xm, n_prof, 'k--', lw=2, label='profile (no particles)')
    for (name, r), c in zip(res.items(), colours):
        idx = nc.start_index(r['J_N'], 0.3)
        size = (np.where(r['J_N'] > 0, r['g_star'], np.nan) if 'g_star' in r
                else r['nucleus_size'])
        a[0].plot(xm, size, color=c, label=name)
        a[1].semilogy(xm, pos(r['J_N']), color=c, label=name)
        a[1].plot(xm[idx], r['J_N'][idx], 'o', color=c, ms=8)
        a[2].semilogy(xm, pos(r['N']), color=c, label=name)
        a[3].plot(xm, n_prof * r['f_pool'], color=c, label=name)
        a[4].plot(xm, r['Fe_nucl'], color=c, label=name + ': in nuclei')
        if np.any(r['Fe_grow'] > 0):
            a[4].plot(xm, r['Fe_nucl'] + r['Fe_grow'], '--', color=c,
                      label=name + ': nuclei + condensed')
    for spec in args.old:
        label, path = spec.split('=', 1) if '=' in spec else ('old', spec)
        d = np.genfromtxt(path, delimiter=',', comments='#', ndmin=2)
        with open(path) as f:
            idx = int(f.readline().split(':')[1])
        fe = d[:, 2] if d.shape[1] > 2 else 8 * d[:, 1]
        a[2].semilogy(d[:, 0] * 1e3, pos(d[:, 1]), color='grey', lw=2.5, label=label)
        a[4].plot(d[:, 0] * 1e3, fe, color='grey', lw=2.5, label=label + ' (8 atoms per seed)')
        a[1].axvline(d[idx, 0] * 1e3, color='grey', ls=':', label=label + ': start')

    a[5].plot(xm, fl['T'], 'k-', label='T')
    a5 = a[5].twinx()
    a5.plot(xm, fl['velocity'], 'tab:green', label='u')
    a5.set_ylabel('u / m/s', color='tab:green')
    a[5].set_ylabel('T / K')
    a[5].set_title('Gas phase (input)')

    a[0].set_ylabel('Atoms per nucleus / -')
    a[0].set_title('Critical cluster g* (CNT) | mean nucleus i+j (kinetic)')
    a[0].set_ylim(0, 20)
    jmax = max(np.nanmax(r['J_N']) for r in res.values())
    a[1].set_ylim(jmax * 1e-8, jmax * 3)
    a[1].set_ylabel('Seed formation rate / 1/(m$^3$ s)')
    a[1].set_title('Instantaneous nucleation (o: SPMC start, 30 % of max)')
    a[2].set_ylabel('Seeds N / 1/m$^3$')
    a[3].set_ylabel('Fe atoms in the gas pool / 1/m$^3$')
    a[3].set_title('Gas Fe pool (FE..FE7) after removal by the estimate')
    a[2].set_title('Cumulative seeds (no coagulation; per m$^3$)')
    a[4].set_ylabel('Fe atoms / 1/m$^3$')
    a[4].set_title('Fe moved to particles by the estimate\n(per m$^3$: falls downstream as the gas expands)')
    for ai in a:
        ai.set_xlabel('DFB / mm')
        ai.set_xlim(0, args.xmax)
        ai.grid(alpha=0.3)
    for ai in (a[3], a[4]):              # linear panels: scale y to the visible x range only
        ymax = max(np.nanmax(np.where(l.get_xdata() <= args.xmax, l.get_ydata(), np.nan))
                   for l in ai.get_lines())
        ai.set_ylim(0, 1.05 * ymax)
    for k in (0, 1, 2, 3):
        a[k].legend(fontsize=8)
    a[4].legend(fontsize=7)
    fig.suptitle(args.title or os.path.basename(args.flame), fontsize=14)
    fig.tight_layout()
    out = args.out or os.path.splitext(args.flame)[0] + '-nucl_compare.png'
    fig.savefig(out)
    print(out)


if __name__ == '__main__':
    main()
