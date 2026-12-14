"""Post-outcome check (amendment A5, asked for by referee R1): inject each gas template into the REAL spectrum and
rerun the whole primary-variant pipeline (stepwise baseline re-selected, errors re-inflated, scan). Pass = TS >= the
test's frozen c*. Covers every primary MIRI test that has an X_det, at X_det, X_det + 0.5 dex and X_det + 1 dex.
python src/inject_real.py            -> detection check (results/injection_real_miri.csv)
python src/inject_real.py coverage   -> limit coverage: every primary test with an X95 (any instrument), inject at X95
                                        and X95 + 0.5 dex; covered = the new X95 is >= the injected X (or no limit)."""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import sys, csv, copy, pickle, warnings, numpy as np
warnings.filterwarnings('ignore')
H = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(H, 'src'))
import detect, fm
MODE = sys.argv[1] if len(sys.argv) > 1 else 'detect'
out = os.path.join(H, 'results', 'injection_real_miri.csv' if MODE == 'detect' else 'injection_real_coverage.csv')
S = {s['sid']: s for s in pickle.load(open(os.path.join(H, 'work', 'spectra.pkl'), 'rb'))}
ALL = list(csv.DictReader(open(os.path.join(H, 'results', 'tests_all.csv'))))
if MODE == 'detect':
    T = [r for r in ALL if r['primary'] == 'True' and 'Mid-Infrared' in r['instrument'] and r['logXdet'] not in ('', 'None', 'nan')]
    REF, DX = 'logXdet', (0.0, 0.5, 1.0)
else:
    T = [r for r in ALL if r['primary'] == 'True' and r['logX95'] not in ('', 'None', 'nan') and float(r['logX95']) <= -1.5]
    REF, DX = 'logX95', (0.0, 0.5)
K, NSH = map(int, os.environ.get('SHARD', '0/1').split('/'))
if NSH > 1:
    T = T[K::NSH]; out = out.replace('.csv', '_part%d.csv' % K)
rows = []
for r in T:
    s = S[r['sid']]
    pl = fm.Planet(s['params'], kind=s['kind'])
    if s['kind'] == 'eclipse':
        pl.Ts = detect.eclipse_Ts(s, pl)
    vname, bg, Pc, mask = detect.variants(pl, s['kind'])[0]
    assert vname == r['variant']
    fam = detect.Family(pl, bg, Pc, mask, fm.lam_mask_for(s['wl'], s['bw']))
    for dx in DX:
        lx = float(r[REF]) + dx
        if lx > -1:
            continue
        t = fm.bin_to(fam.lam, fam.delta(r['gas'], [10 ** lx])[0], s['wl'], s['bw'])
        s2 = copy.deepcopy(s); s2['d'] = s['d'] + t
        res = detect.run_spectrum(s2, gases=[r['gas']], variant_names=[vname], nsim=20000)['tests'][0]
        x95n = res['logX95']
        rows.append(dict(sid=r['sid'], pl_name=r['pl_name'], gas=r['gas'], kind=r['kind'], instrument=r['instrument'],
                         logXdet=r['logXdet'], logX95=r['logX95'], log_inj=lx, logX95_new=x95n,
                         covered=(x95n is None) or (x95n >= lx - 1e-9),
                         TS=round(res['TS'], 3), cstar=r['cstar'], passed=res['TS'] >= float(r['cstar']),
                         logX_hat=res['logX_hat'], known_sel=';'.join(res['known_sel'])))
        print(rows[-1], flush=True)
w = csv.DictWriter(open(out, 'w'), fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
for dx in DX:
    sub = [x for x in rows if abs(x['log_inj'] - float(x[REF]) - dx) < 1e-9]
    print('%s + %.1f dex: %d of %d recovered, limit covers the injection in %d' % (REF, dx, sum(x['passed'] for x in sub), len(sub), sum(x['covered'] for x in sub)))
