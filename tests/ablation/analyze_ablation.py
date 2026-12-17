#!/usr/bin/env python3
"""
SIMMSUS - analysis of the ablation campaign (run_ablation.sh).

Usage:  analyze_ablation.py <runs_dir>

For every case and executable (B0 ... B17), over the last 30% of the run:
  Mz        mean magnetization along the field, averaged in time for each
            realization; mean and standard error (SE) among realizations
  S         nematic order parameter (nematic_order.plt)
  overlap   fraction of overlapping pairs and mean overlap depth
  g_max     maximum of g(r) for 1.5 <= r <= 2.5 (contact peak)
  U         mean sedimentation velocity (average_velocity.plt, S1 cases)

The effect of each correction is the difference between consecutive
executables, with significance z = |delta| / sqrt(SE_a^2 + SE_b^2);
z > 3 is taken as a real (statistically resolved) effect.

Writes <runs_dir>/ablation_report.md, *.dat tables and, if gnuplot is
available, ablation_*.png plots. Only the Python standard library is used.
"""
import math
import os
import re
import subprocess
import sys

STAGES = ['B0', 'B1', 'B2', 'B3', 'B4', 'B5', 'B6', 'B7', 'B8', 'B9', 'B10', 'B11', 'B12', 'B13', 'B14', 'B15', 'B16', 'B17']
FIX = {'B1': 'contorno periódico', 'B2': 'repulsão/contato',
       'B3': 'imagem mínima dipolar', 'B4': 'gerador aleatório',
       'B5': 'pré-fatores de lambda + Ewald recíproco',
       'B6': 'gerador portável (xoshiro128**)',
       'B7': 'soma recíproca da HI',
       'B8': 'HI de pares sobrepostos',
       'B9': 'dipolos sobrepostos saturados',
       'B10': 'cisalhamento sem acumulo',
       'B11': 'Lees-Edwards completo',
       'B12': 'forcas de Ewald sem atraso',
       'B13': 'rotacao exata do dipolo',
       'B14': 'sem relaxacao rotacional',
       'B15': 'auto contact stiffness',
       'B16': 'equilibrated initial arrangement',
       'B17': 'Brownian noise consistent with HI'}
WINDOW = 0.30
NUM = re.compile(r'[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?')


def rows(path):
    """Numerical rows of a Tecplot-like file (header lines skipped)."""
    out = []
    with open(path) as f:
        for line in f:
            if 'Variables' in line or 'zone' in line.lower():
                continue
            v = [float(x) for x in NUM.findall(line)]
            if v:
                out.append(v)
    return out


def window(data, tcol=0):
    if not data:
        return []
    t0 = data[0][tcol] + (1.0 - WINDOW) * (data[-1][tcol] - data[0][tcol])
    return [r for r in data if r[tcol] >= t0]


def mean_se(values):
    n = len(values)
    if n == 0:
        return float('nan'), float('nan')
    m = sum(values) / n
    if n < 2:
        return m, float('nan')
    var = sum((x - m) ** 2 for x in values) / (n - 1)
    return m, math.sqrt(var / n)


def config_value(simconfig, key):
    with open(simconfig) as f:
        for line in f:
            if line.strip().startswith(key):
                return line.split(':', 1)[1].strip()
    return None


def analyze_run(d):
    res = {}
    rea = int(config_value(os.path.join(d, 'simconfig.dat'), 'NUMBER OF REALIZATIONS'))

    p = os.path.join(d, 'magnetization_realizations.plt')
    if os.path.isfile(p):
        w = window(rows(p))
        per_rea = {}
        for t, j, mx, my, mz in w:
            per_rea.setdefault(int(j), []).append(mz)
        res['Mz'] = mean_se([sum(v) / len(v) for v in per_rea.values()])

    p = os.path.join(d, 'nematic_order.plt')
    if os.path.isfile(p):
        w = window(rows(p))
        res['S'] = (sum(r[1] for r in w) / len(w), float('nan'))

    p = os.path.join(d, 'contacts.plt')
    if os.path.isfile(p):
        w = window(rows(p))
        res['overlap'] = (sum(r[1] for r in w) / len(w), float('nan'))
        res['depth'] = (sum(r[3] for r in w) / len(w), float('nan'))

    p = os.path.join(d, 'pair_distribution.plt')
    if os.path.isfile(p):
        g = [r[1] for r in rows(p) if 1.5 <= r[0] <= 2.5]
        if g:
            res['g_max'] = (max(g), float('nan'))

    p = os.path.join(d, 'average_velocity.plt')
    if os.path.isfile(p):
        w = window(rows(p), tcol=7)
        u = sum(r[2] for r in w) / len(w)
        du = sum(r[6] for r in w) / len(w)
        res['U'] = (u, du / math.sqrt(rea))
    return res


def fmt(v):
    m, se = v
    if math.isnan(m):
        return '-'
    if math.isnan(se):
        return f'{m:.4g}'
    return f'{m:.4f} ± {se:.4f}'


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        return 2
    runs = os.path.abspath(sys.argv[1])
    cases = sorted(c for c in os.listdir(runs) if os.path.isdir(os.path.join(runs, c)))
    results = {}
    for c in cases:
        for b in STAGES:
            d = os.path.join(runs, c, b)
            if os.path.isfile(os.path.join(d, 'DONE')):
                results[(c, b)] = analyze_run(d)

    report = ['# Ablação das correções do SIMMSUS', '',
              f'Médias nos últimos {int(WINDOW*100)}% de cada simulação. '
              '`±` = erro padrão entre realizações independentes. '
              'Δ = efeito da correção (executável atual − anterior); '
              '**z = |Δ|/σ_Δ > 3** indica efeito estatisticamente resolvido.', '']

    quantities = [('Mz', 'Magnetização ⟨Mz⟩'), ('U', 'Velocidade de sedimentação ⟨W⟩'),
                  ('S', 'Ordem nemática S'), ('overlap', 'Fração de pares sobrepostos'),
                  ('depth', 'Sobreposição média'), ('g_max', 'Pico de g(r) no contato')]
    for key, title in quantities:
        present = [c for c in cases if any(key in results.get((c, b), {}) for b in STAGES)]
        if not present:
            continue
        report += [f'## {title}', '', '| caso | ' + ' | '.join(STAGES) + ' |',
                   '|---|' + '---|' * len(STAGES)]
        for c in present:
            report.append(f'| {c} | ' + ' | '.join(fmt(results.get((c, b), {}).get(key, (float("nan"),) * 2))
                                                     for b in STAGES) + ' |')
        report.append('')
        if key in ('Mz', 'U'):
            report += [f'**Efeito de cada correção sobre {key}** (Δ e z)', '',
                       '| caso | ' + ' | '.join(f'{b}: {FIX[b]}' for b in STAGES[1:]) + ' |',
                       '|---|' + '---|' * (len(STAGES) - 1)]
            for c in present:
                cells = []
                for a, b in zip(STAGES[:-1], STAGES[1:]):
                    va = results.get((c, a), {}).get(key)
                    vb = results.get((c, b), {}).get(key)
                    if not va or not vb:
                        cells.append('-')
                        continue
                    delta = vb[0] - va[0]
                    sig = math.sqrt(va[1] ** 2 + vb[1] ** 2)
                    z = abs(delta) / sig if sig > 0 else float('inf')
                    cells.append(f'{delta:+.4f} (z={z:.1f}{" **" if z > 3 else ""})')
                report.append(f'| {c} | ' + ' | '.join(cells) + ' |')
            report.append('')

    with open(os.path.join(runs, 'ablation_report.md'), 'w') as f:
        f.write('\n'.join(report) + '\n')

    # Tables for gnuplot: one file per family of cases, one block per stage
    def family(prefix, param):
        name = os.path.join(runs, f'ablation_{prefix}.dat')
        with open(name, 'w') as f:
            for b in STAGES:
                f.write(f'# {b}\n')
                members = [c for c in cases if c.startswith(prefix)]
                # lambda = 1 of the M2 series is the case M1_phi0.15
                if prefix == 'M2' and 'M1_phi0.15' in cases:
                    members = ['M1_phi0.15'] + members
                for c in members:
                    r = results.get((c, b))
                    if not r:
                        continue
                    x = 1.0 if c == 'M1_phi0.15' and prefix == 'M2' else float(c.split(param)[1])
                    q = r.get('U') or r.get('Mz')
                    ov = r.get('overlap', (float('nan'),))[0]
                    f.write(f'{x} {q[0]} {q[1]} {ov}\n')
                f.write('\n\n')
        return name

    for prefix, param in (('M1', 'phi'), ('M2', 'lambda'), ('S1', 'phi')):
        family(prefix, param)
    literature(runs)
    write_gnuplot(runs)
    print('\n'.join(report))
    print(f'\nReport: {os.path.join(runs, "ablation_report.md")}')
    return 0


def literature(runs):
    """Literature curves of the dipolar validation (phi vs phi*M), one block
    per model, in the normalization used by its postprocess.sh."""
    here = os.path.dirname(os.path.abspath(__file__))
    src = os.path.join(here, 'cases', 'literature_magnetization.dat')
    out = os.path.join(runs, 'ablation_literature.dat')
    if not os.path.isfile(src):
        return
    with open(src) as f, open(out, 'w') as g:
        first = True
        for line in f:
            if line.lower().startswith('zone'):
                if not first:
                    g.write('\n\n')
                g.write('# ' + line.split('"')[1] + '\n')
                first = False
            elif NUM.match(line.strip()):
                g.write(line)


def write_gnuplot(runs):
    gp = os.path.join(runs, 'plot_ablation.gnu')
    with open(gp, 'w') as f:
        f.write('''set terminal pngcairo size 1000,700 enhanced font "Helvetica,14"
set key outside right
set grid
stages = "''' + ' '.join(STAGES) + '''"

set output "ablation_M1.png"
set xlabel "{/Symbol f}"; set ylabel "<M_z>"
plot for [i=0:words(stages)-1] "ablation_M1.dat" index i using 1:2:3 with yerrorlines lw 2 title word(stages,i+1)

set output "ablation_M1_literature.png"
set xlabel "{/Symbol f}"; set ylabel "{/Symbol f} <M_z>"
models = "Langevin MMF1 MMF2"
plot for [i=0:2] "ablation_literature.dat" index i using 1:2 with lines lw 3 lc rgb word("black gray50 gray75",i+1) title word(models,i+1), \\
     for [i=0:words(stages)-1] "ablation_M1.dat" index i using 1:($1*$2):($1*$3) with yerrorbars pt 7 title word(stages,i+1)

set output "ablation_M2.png"
set xlabel "{/Symbol l}"; set ylabel "<M_z>"
plot for [i=0:words(stages)-1] "ablation_M2.dat" index i using 1:2:3 with yerrorlines lw 2 title word(stages,i+1)

set output "ablation_S1.png"
set xlabel "{/Symbol f}"; set ylabel "<W>"
plot for [i=0:words(stages)-1] "ablation_S1.dat" index i using 1:2:3 with yerrorlines lw 2 title word(stages,i+1)

set output "ablation_overlap.png"
set logscale y
set xlabel "{/Symbol f}"; set ylabel "fraction of overlapping pairs"
plot for [i=0:words(stages)-1] "ablation_M1.dat" index i using 1:4 with linespoints lw 2 title word(stages,i+1)
''')
    try:
        subprocess.run(['gnuplot', gp], cwd=runs, check=True, capture_output=True)
        print(f'Plots: {runs}/ablation_*.png')
    except (OSError, subprocess.CalledProcessError):
        print(f'gnuplot not available or failed; plot later with: gnuplot {gp}')


if __name__ == '__main__':
    sys.exit(main())
