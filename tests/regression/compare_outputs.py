#!/usr/bin/env python3
"""
SIMMSUS - comparison of the output files of two runs.

Usage:
    compare_outputs.py <reference_dir> <new_dir> [--tol REL]

Without --tol, files must be byte-identical (exact regression, used in the
SERIAL refactoring checks). With --tol, numerical tokens are compared with
a mixed tolerance |a-b| <= REL*max(|a|,|b|,1e-6) and the first line where
the tolerance is exceeded is reported (useful for OPENACC builds, whose
floating point summation order differs).

Exit status: 0 if every reference file matches, 1 otherwise.
"""
import os
import re
import sys

NUM = re.compile(r'[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?')


def compare_exact(ref, new):
    with open(ref, 'rb') as a, open(new, 'rb') as b:
        return a.read() == b.read(), ''


def compare_tol(ref, new, tol):
    with open(ref) as a, open(new) as b:
        la, lb = a.readlines(), b.readlines()
    if len(la) != len(lb):
        return False, f'line count {len(la)} != {len(lb)}'
    worst = 0.0
    for n, (x, y) in enumerate(zip(la, lb), start=1):
        va, vb = NUM.findall(x), NUM.findall(y)
        if len(va) != len(vb):
            return False, f'line {n}: different number of values'
        for p, q in zip(va, vb):
            fp, fq = float(p), float(q)
            err = abs(fp - fq) / max(abs(fp), abs(fq), 1e-6)
            worst = max(worst, err)
            if err > tol:
                return False, f'line {n}: {p} vs {q} (rel. diff {err:.2e})'
    return True, f'max rel. diff {worst:.2e}'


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
