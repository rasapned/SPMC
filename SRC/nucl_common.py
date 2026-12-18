"""Shared parts of the nucleation estimators (SRC/nuclest.py: CNT, SRC/nuclkin.py: kinetic).

The estimators follow a gas parcel along the flame axis (time from dz/u) and integrate,
per unit mass so that thermal expansion is accounted for:

    phi_N    = N / rho          seeds (particles) per kg
    phi_Fe_n = Fe_nucl / rho    Fe atoms locked in nuclei when they formed, per kg
    phi_Fe_g = Fe_grow / rho    Fe atoms condensed onto seeds (kinetic, optional), per kg

The Fe pool at a point is the profile pool (sum of k*X_FEk*p/kT, the species of
nucleation.added_species in part_params.yaml, the same pool SPMC uses in 'add' mode)
minus everything removed so far, converted with the local density:

    n_pool(x) = n_pool,profile(x) - (phi_Fe_n + phi_Fe_g) * rho(x)

Output file (<case>_results/<case>-nuclest.csv), read by SRC/SPMC-0D-main-*.py:

    # Start position index: <i>
    # method: ... columns: x [m], N_seeds [1/m3], Fe_nucl [atoms/m3]
    x, N, Fe_nucl
"""
import math

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import yaml

# Constants (same values as SPMC)
PI = math.pi
N_A = 6.02214129e+23            # 1/mol
R_m = 8.3145                    # J/mol/K
k_B = R_m / N_A                 # J/K
m_a_Fe = 55.845e-3              # kg/mol
m1_Fe = m_a_Fe / N_A            # kg, one Fe atom
rho_Fe = 7000.0                 # kg/m3, liquid Fe (default; liquid_fe_density reads part_params.yaml)

DEFAULT_POOL = [('FE', 1), ('FE2', 2), ('FE3', 3), ('FE4', 4), ('FE5', 5), ('FE6', 6), ('FE7', 7)]


# ---------------------------------------------------------------- input
def read_case(case_file):
    """Key/value pairs of a .case file (first token = key, second = value, '#' = comment)."""
    vals = {}
    with open(case_file) as f:
        for line in f:
            tok = line.split('#', 1)[0].split()
            if len(tok) >= 2:
                vals[tok[0]] = tok[1]
    return vals


def case_name(case_file):
    return case_file.split('.')[0]


def load_conf(path='part_params.yaml'):
    with open(path) as f:
        return yaml.safe_load(f)


def estimator_conf(conf):
    """nucleation.estimator block of part_params.yaml, with defaults."""
    est = dict(cnt_supersat='sum', cnt_seed='merge', n_crit='auto', diameters='mechanism', growth=True, kelvin=False)
    est.update((conf.get('nucleation') or {}).get('estimator') or {})
    if est['n_crit'] == 'auto':
        est['n_crit'] = int(conf['particle']['initial']['n_Fe'])
    est['n_crit'] = int(est['n_crit'])
    return est


def liquid_fe_density(conf):
    """Liquid Fe density (kg/m3), the one SPMC uses: particle.material.rho_liquid at O/Fe 0,
    else evaporation.hk.Fe.rho, else 7000."""
    liq = ((conf.get('particle') or {}).get('material') or {}).get('rho_liquid') or {}
    if liq.get('rho'):
        if float(liq.get('OFe', [0.0])[0]) != 0.0:
            raise ValueError('particle.material.rho_liquid: OFe must start at 0 (pure Fe)')
        return float(liq['rho'][0])
    hk_fe = (((conf.get('evaporation') or {}).get('hk') or {}).get('Fe') or {})
    return float(hk_fe.get('rho', rho_Fe))


def fe_pool(conf):
    """[(species, Fe atoms)] of the gas Fe pool: nucleation.added_species of part_params.yaml."""
    nucl = conf.get('nucleation') or {}
    added = nucl.get('added_species')
    if nucl.get('mode') != 'add':
        print(f"WARNING: nucleation.mode is '{nucl.get('mode')}', the estimator still uses "
              "the cluster species of added_species (or FE..FE7) as the Fe pool")
    if not added:
        return list(DEFAULT_POOL)
    return [(str(a['name']).upper(), int(a['factor'])) for a in added]


def load_flame(path):
    """Flame CSV as {column name: array}, by name (column order does not matter)."""
    with open(path) as f:
        header = f.readline().strip().split(',')
    data = np.loadtxt(path, delimiter=',', skiprows=1, ndmin=2)
    if data.shape[1] != len(header):
        raise ValueError(f'{path}: {len(header)} header names but {data.shape[1]} columns')
    fl = {name.strip(): data[:, j] for j, name in enumerate(header)}
    for need in ('grid', 'velocity', 'T', 'density', 'pressure'):
        if need not in fl:
            raise KeyError(f'{path}: column {need!r} missing')
    return fl


def lagrangian_time(x, u):
    """Residence time along the axis, trapezoid in u (same as SPMC)."""
    t = np.zeros_like(x)
    t[1:] = np.cumsum(np.diff(x) / (0.5 * (u[1:] + u[:-1])))
    return t


def pool_profile(fl, pool):
    """Fe atoms per m3 in the pool species, from the (undepleted) profile."""
    ntot = fl['pressure'] / (k_B * fl['T'])
    n = np.zeros_like(ntot)
    for name, k in pool:
        col = 'X_' + name
        if col not in fl:
            raise KeyError(f'flame CSV has no column {col} (needed for the Fe pool)')
        n += k * fl[col] * ntot
    return n


# ---------------------------------------------------------------- integration
def integrate(fl, pool, rates, max_frac=0.01, max_sub=20000):
    """Integrate seeds and removed Fe along the axis.

    rates(i, f, phi) -> dict with J_N [1/m3/s], J_Fe [atoms/m3/s] (Fe into nuclei),
    optional R_grow [atoms/m3/s] (Fe condensing onto seeds), and optional extra scalars
    (recorded per point). i: grid point, f: remaining fraction of the profile pool at i,
    phi: dict with N, Fe_n, Fe_g per kg.

    Gas state is frozen at point i over [t_i, t_i+1]; the interval is sub-stepped so that
    one step removes at most max_frac of the remaining pool (at most max_sub sub-steps).
    """
    x, rho = fl['grid'], fl['density']
    t = lagrangian_time(x, fl['velocity'])
    n_prof = pool_profile(fl, pool)
    npts = len(x)

    phi = dict(N=0.0, Fe_n=0.0, Fe_g=0.0)
    out = dict(t=t, n_prof=n_prof, N=np.zeros(npts), Fe_nucl=np.zeros(npts),
               Fe_grow=np.zeros(npts), f_pool=np.zeros(npts), J_N=np.zeros(npts))
    extras = {}

    def remaining(i):
        avail = n_prof[i] - (phi['Fe_n'] + phi['Fe_g']) * rho[i]
        return max(avail, 0.0)

    for i in range(npts):
        pool_i = remaining(i)
        f = pool_i / n_prof[i] if n_prof[i] > 0 else 0.0
        r = rates(i, f, phi)
        out['N'][i] = phi['N'] * rho[i]
        out['Fe_nucl'][i] = phi['Fe_n'] * rho[i]
        out['Fe_grow'][i] = phi['Fe_g'] * rho[i]
        out['f_pool'][i] = f
        out['J_N'][i] = r['J_N']
        for k, v in r.items():
            if k not in ('J_N', 'J_Fe', 'R_grow'):
                extras.setdefault(k, np.full(npts, np.nan))[i] = v
        if i == npts - 1:
            break

        dt = t[i + 1] - t[i]
        tau = 0.0
        while tau < dt * (1 - 1e-12):
            removal = r['J_Fe'] + r.get('R_grow', 0.0)
            h = dt - tau
            if removal > 0.0:
                h = min(h, max(max_frac * pool_i / removal, dt / max_sub))
            scale = 1.0
            if removal * h > pool_i:            # cannot remove more than is there
                scale = pool_i / (removal * h) if removal > 0 else 0.0
            phi['N'] += scale * r['J_N'] * h / rho[i]
            phi['Fe_n'] += scale * r['J_Fe'] * h / rho[i]
            phi['Fe_g'] += scale * r.get('R_grow', 0.0) * h / rho[i]
            tau += h
            if tau >= dt * (1 - 1e-12):
                break
            pool_i = remaining(i)
            r = rates(i, pool_i / n_prof[i] if n_prof[i] > 0 else 0.0, phi)

    out.update(extras)
    return out


def start_index(J, frac):
    """First point where the seed formation rate exceeds frac * its maximum."""
    jmax = np.nanmax(J)
    if not jmax > 0:
        raise RuntimeError('no nucleation anywhere on the profile')
    return int(np.nonzero(J > frac * jmax)[0][0])


# ---------------------------------------------------------------- output
def write_nuclest(path, x, N, Fe_nucl, idx, method):
    with open(path, 'w') as f:
        f.write(f'# Start position index: {idx} \n')
        f.write(f'# method: {method}   columns: x [m], N_seeds [1/m3], Fe_nucl [atoms/m3]\n')
        for row in zip(x, N, Fe_nucl):
            f.write(','.join(f'{v:.9e}' for v in row) + '\n')


def plot(path, x, res, idx, title, panel4=None, xlim_mm=15):
    """2x2 overview: seed rate, seeds, Fe removed vs pool, and one method-specific panel."""
    xm = x * 1e3
    fig, ax = plt.subplots(2, 2, figsize=(13, 9), dpi=100)
    a = ax.flatten()
    a[0].semilogy(xm, np.where(res['J_N'] > 0, res['J_N'], np.nan))
    a[0].set_ylabel('Seed formation rate / 1/(m$^3$ s)')
    a[1].semilogy(xm, np.where(res['N'] > 0, res['N'], np.nan))
    a[1].set_ylabel('Seeds N / 1/m$^3$')
    a[2].plot(xm, res['n_prof'], 'k--', label='Fe pool, profile')
    a[2].plot(xm, res['n_prof'] * res['f_pool'], 'k-', label='Fe pool, depleted')
    a[2].plot(xm, res['Fe_nucl'], label='Fe in nuclei')
    if np.any(res['Fe_grow'] > 0):
        a[2].plot(xm, res['Fe_grow'], label='Fe condensed on seeds')
    a[2].set_ylabel('Fe atoms / 1/m$^3$')
    a[2].legend(fontsize=9)
    if panel4:
        lab, y, kw = panel4
        a[3].plot(xm, y, **kw)
        a[3].set_ylabel(lab)
    for ai in a:
        ai.set_xlabel('DFB / mm')
        ai.set_xlim(0, xlim_mm)
        ai.axvline(xm[idx], color='grey', lw=0.8, ls=':')
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
