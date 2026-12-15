#!/usr/bin/env python3
"""Convert an ember profile (profNow.h5) into the SPMC flame CSV.

The output has the same columns, in the same order, as the file flame.py writes:

    grid,velocity,spread rate,lambda,pressure,T,density,X_<species>...

- velocity = V / rho (ember stores the mass flux V = rho*u)
- X from Y with the mechanism's molecular weights (the mechanism must be the one
  of the ember run: Y is stored in its species order)
- spread rate and lambda are not used by SPMC or nuclest; they are written as 0
- the profile is cut where u first drops below --umin (stagnation plane, where
  the residence time integral dz/u diverges)

Usage:
    python SRC/gas2spmc.py <profNow.h5> <mechanism.yaml> <out.csv> [--umin 0.1]
"""
import argparse

import cantera as ct
import h5py
import numpy as np


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('h5', help='ember profile, e.g. run/.../profNow.h5')
    ap.add_argument('mechanism', help='mechanism used by the ember run')
    ap.add_argument('out', help='output CSV, e.g. <case>_results/<case>-cantera.csv')
    ap.add_argument('--umin', type=float, default=0.1,
                    help='cut the profile where u first drops below this [m/s] (default 0.1)')
    args = ap.parse_args()

    with h5py.File(args.h5, 'r') as f:
        x = f['x'][:]
        T = f['T'][:]
        Y = f['Y'][:]
        rho = f['rho'][:]
        V = f['V'][:]
        P = float(np.atleast_1d(f['P'][()])[0])

    gas = ct.Solution(args.mechanism)
    if Y.shape[0] != gas.n_species:
        raise ValueError(f'{args.h5} has {Y.shape[0]} species, '
                         f'{args.mechanism} has {gas.n_species}: wrong mechanism?')

    u = V / rho
    below = np.nonzero(u < args.umin)[0]
    below = below[below > 0]
    n = below[0] if len(below) else len(x)
    if n < 2:
        raise ValueError(f'u < {args.umin} m/s already at the inlet')

    W = gas.molecular_weights[:, None]
    Wmix = 1.0 / np.sum(Y / W, axis=0)
    X = Y * Wmix / W

    header = ('grid,velocity,spread rate,lambda,pressure,T,density,X_'
              + ',X_'.join(gas.species_names))
    zeros = np.zeros(n)
    cols = [x[:n], u[:n], zeros, zeros, np.full(n, P), T[:n], rho[:n], *X[:, :n]]
    np.savetxt(args.out, np.column_stack(cols), delimiter=',', fmt='%.9e',
               header=header, comments='')
    print(f'{args.out}: {n} of {len(x)} points, x = 0 .. {x[n-1]*1e3:.2f} mm '
          f'(cut at u < {args.umin} m/s), P = {P:.0f} Pa')


if __name__ == '__main__':
    main()
