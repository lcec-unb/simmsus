#!/usr/bin/env python3
"""
SIMMSUS - comparison of the output files of two runs.

Usage:
    compare_outputs.py <reference_dir> <new_dir> [--tol TOL]

Without --tol, files must be byte-identical (exact regression: same compiler
and SERIAL mode as the references).

With --tol (other compilers, OPENMP and OPENACC builds) the round-off errors
differ, and they are amplified by the particle contacts until the
trajectories become uncorrelated. Therefore:
  - time records: the first half of each file is compared, value by value,
    with |a-b| <= TOL * max|column|. Scaling by the column avoids meaningless
    relative errors of values close to zero;
  - files in STATISTICS (averages over the whole run and histograms): only
    the layout is compared (number of lines and of values per line; a NaN
    changes the number of values);
  - velocity files (velocity*.plt): only the layout. The velocity responds
    to the stiff contacts, which amplify the different roundings well before
    the half of the run; the displacement files, its integral, are compared
    value by value.

Exit status: 0 if every reference file matches, 1 otherwise.
"""
import os
import re
import sys

# Computed from the whole run: no first half to compare
STATISTICS = {
    'average_velocity.plt', 'variance.plt', 'self_correlation.plt',
    'correlation_time.plt', 'pair_distribution.plt',
    'nematic_autocorrelation.plt', 'nematic_correlation_time.plt',
    'nematic_relaxation.dat', 'velocity_statistics.dat',
}

NUM = re.compile(r'[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?')


def compare_exact(ref, new):
    with open(ref, 'rb') as a, open(new, 'rb') as b:
        return a.read() == b.read(), ''


def data_rows(path):
    """(line number, values) of every line, titles excluded."""
    with open(path) as f:
        lines = f.readlines()
    return len(lines), [(n, [float(v) for v in NUM.findall(x)])
                        for n, x in enumerate(lines, start=1)
                        if 'Variables' not in x]


def compare_tol(ref, new, tol):
    na, a = data_rows(ref)
    nb, b = data_rows(new)
    if na != nb:
        return False, f'line count {na} != {nb}'
    for (n, va), (_, vb) in zip(a, b):
        if len(va) != len(vb):
            return False, f'line {n}: {len(va)} values != {len(vb)}'
    name = os.path.basename(ref)
    if name in STATISTICS or name.startswith('velocity'):
        return True, 'layout only'

    # A column is identified by the number of values of the line and the
    # position in it (xyz files mix lines with different meanings)
    scale = {}
    for _, va in a:
        for i, v in enumerate(va):
            key = (len(va), i)
            scale[key] = max(scale.get(key, 1e-6), abs(v))
    worst = 0.0
    for (n, va), (_, vb) in zip(a[:(len(a) + 1)//2], b):
        for i, (p, q) in enumerate(zip(va, vb)):
            err = abs(p - q)/scale[(len(va), i)]
            worst = max(worst, err)
            if err > tol:
                return False, f'line {n}: {p} vs {q} (diff/max column {err:.2e})'
    return True, f'max diff/max column {worst:.2e}'


def main():
    args = sys.argv[1:]
    tol = None
    if '--tol' in args:
        i = args.index('--tol')
        tol = float(args[i + 1])
        del args[i:i + 2]
    if len(args) != 2:
        print(__doc__)
        return 2
    refdir, newdir = args
    ok_all = True
    for name in sorted(os.listdir(refdir)):
        ref = os.path.join(refdir, name)
        new = os.path.join(newdir, name)
        if not os.path.isfile(ref):
            continue
        if not os.path.isfile(new):
            print(f'  MISSING  {name}')
            ok_all = False
            continue
        ok, info = compare_exact(ref, new) if tol is None else compare_tol(ref, new, tol)
        print(f"  {'OK  ' if ok else 'FAIL'}     {name}  {info}")
        ok_all &= ok
    return 0 if ok_all else 1


if __name__ == '__main__':
    sys.exit(main())
