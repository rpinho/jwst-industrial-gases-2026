"""Pass 2: global look-elsewhere threshold, p-values, injection-recovery, candidate screen, tables.
usage: stats.py [survey|controls]"""
import os, sys, glob, pickle, json, csv
import numpy as np
H = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(H, 'src'))
from detect import LOGX, XG
ALPHA = 0.01
N_INJ = 200
INJ_IDX = list(range(0, len(LOGX), 2))  # 0.5 dex grid
EARTH = {'CFC11': 226.2e-12, 'CFC12': 503.1e-12, 'CF4': 85.5e-12, 'SF6': 9.95e-12, 'NF3': 2.05e-12}  # AR6 WG1 Table 2.2 (2019)


def load(kind):
    d = os.path.join(H, 'work', 'res' if kind == 'survey' else 'controls')
    return [pickle.load(open(f, 'rb')) for f in sorted(glob.glob(os.path.join(d, '*.pkl')))]


def threshold(null, alpha_eff):
    return null['t0'] + null['beta'] * np.log(null['p0'] / alpha_eff)


def p_local(TS, null):
    top = null['top']; N = null['n_sim']
    if TS <= 0:
        return 1.0
    if TS < top[0]:
        return float('nan')  # > TOPK/N; not resolved (not needed for a candidate)
    k = int((top >= TS).sum())
    if k >= 10:
        return (1 + k) / (1 + N)
    return float(min(null['p0'] * np.exp(-(TS - null['t0']) / null['beta']), (1 + k) / (1 + N)))


def inj_rates(G, cstar, rng):
    G = G.astype(float)
    w, V = np.linalg.eigh(G); L = V * np.sqrt(np.clip(w, 0, None)); dg = np.diag(G)
    rates = {}
    for k in INJ_IDX:
        z = rng.standard_normal((N_INJ, len(w))) @ L.T
        ts = np.maximum(0, (2 * G[k][None, :] + 2 * z - dg[None, :]).max(1))
        rates[float(LOGX[k])] = float((ts >= cstar).mean())
    return rates


def main(kind='survey'):
    R = load(kind)
    tests = [(o, t) for o in R for t in o['tests']]
    if kind == 'survey':
        prim = [(o, t) for o, t in tests if t['primary'] and t.get('covered')]
        N = len(prim)
    else:
        N = int(json.load(open(os.path.join(H, 'work', 'survey_N.json')))['N_tests']) if os.path.exists(os.path.join(H, 'work', 'survey_N.json')) else 1800
    aeff = ALPHA / N
    rng = np.random.default_rng(7)
    rows = []
    for o, t in tests:
        if not t.get('covered') or 'null' not in t:
            continue
        c = threshold(t['null'], aeff)
        p = p_local(t['TS'], t['null'])
        rates = inj_rates(t['G'], c, rng)
        xdet = next((x for x, r in sorted(rates.items()) if r >= 0.5), None)
        # C3: injections where the noise-free Delta chi2 >= 2 c*
        dg = np.diag(t['G'].astype(float))
        k2 = next((k for k in INJ_IDX if dg[k] >= 2 * c), None)
        c3 = None if k2 is None else rates[float(LOGX[k2])]
        fake = t.get('TS_fake')
        row = dict(sid=o['sid'], pl_name=o['pl_name'], kind=o['kind'], instrument=o['instrument'], Rp_e=o.get('Rp_e'), T=o.get('T'),
                   variant=t['variant'], primary=t['primary'], gas=t['gas'], n=t['n'], chi2nu=round(t['chi2nu'], 3), infl=round(t['infl'], 3),
                   known_sel=';'.join(t['known_sel']), TS=round(t['TS'], 3), TS_A=round(t['TS_A'], 3), cstar=round(c, 3), p_local=p,
                   pass_thr=bool(t['TS'] >= c), logX_hat=t['logX_hat'], logX95=t['logX95'], logXdet=xdet, c3_rate=c3,
                   fake_max=None if fake is None else round(float(np.max(fake)), 3),
                   p_shift=None if fake is None else float(np.mean(fake >= t['TS'])) if t['TS'] > 0 else 1.0,
                   fake_over_thr=None if fake is None else int((fake >= c).sum()), n_fake=None if fake is None else len(fake),
                   maxdepth_ppm=round(t['maxdepth_ppm'], 4), mass_flag=o.get('mass_flag', ''))
        rows.append(row)
    out = os.path.join(H, 'work', 'stats_%s.pkl' % kind)
    pickle.dump(dict(N=N, alpha=ALPHA, rows=rows), open(out, 'wb'))
    if kind == 'survey':
        json.dump(dict(N_tests=N, alpha=ALPHA, alpha_eff=aeff), open(os.path.join(H, 'work', 'survey_N.json'), 'w'))
    keys = list(rows[0].keys())
    with open(os.path.join(H, 'work', 'stats_%s.csv' % kind), 'w', newline='') as f:
        w = csv.DictWriter(f, keys); w.writeheader(); w.writerows(rows)
    print(kind, 'N_tests', N, 'alpha_eff %.2e' % aeff, 'rows', len(rows))
    return rows


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'survey')
