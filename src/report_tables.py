"""Build results/*.csv and results/summary.json from stats + candidates."""
import os, sys, pickle, json, csv, collections
import numpy as np
H = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(H, 'src'))
from stats import EARTH
OUT = os.path.join(H, 'results')
GASES = ['NO2', 'CFC11', 'CFC12', 'CF4', 'NF3', 'SF6']


def wcsv(name, rows):
    if not rows:
        return
    with open(os.path.join(OUT, name), 'w', newline='') as f:
        w = csv.DictWriter(f, list(rows[0].keys())); w.writeheader(); w.writerows(rows)


def main():
    os.makedirs(OUT, exist_ok=True)
    st = pickle.load(open(os.path.join(H, 'work', 'stats_survey.pkl'), 'rb'))
    rows = st['rows']
    keep = ['sid', 'pl_name', 'kind', 'instrument', 'Rp_e', 'T', 'variant', 'primary', 'gas', 'n', 'chi2nu', 'infl', 'known_sel', 'TS',
            'TS_A', 'cstar', 'p_local', 'pass_thr', 'logX_hat', 'logX95', 'logXdet', 'c3_rate', 'fake_max', 'p_shift', 'maxdepth_ppm', 'mass_flag']
    wcsv('tests_all.csv', [{k: r[k] for k in keep} for r in rows])
    # per planet x gas x variant: best limits
    grp = collections.defaultdict(list)
    for r in rows:
        grp[(r['pl_name'], r['gas'], r['variant'])].append(r)
    lim = []
    for (p, g, v), L in sorted(grp.items()):
        x95 = [r for r in L if r['logX95'] is not None]
        xd = [r for r in L if r['logXdet'] is not None]
        b95 = min(x95, key=lambda r: r['logX95']) if x95 else None
        bd = min(xd, key=lambda r: r['logXdet']) if xd else None
        row = dict(pl_name=p, gas=g, variant=v, primary=L[0]['primary'], Rp_e=round(L[0]['Rp_e'], 3) if L[0]['Rp_e'] else None,
                   T_K=round(L[0]['T'], 0) if L[0]['T'] else None, n_spectra_covered=len(L),
                   best_logX95=None if not b95 else b95['logX95'], best_logX95_sid=None if not b95 else b95['sid'],
                   best_logX95_instr=None if not b95 else b95['instrument'], best_logX95_kind=None if not b95 else b95['kind'],
                   n_spectra_with_X95=len(x95),
                   best_logXdet=None if not bd else bd['logXdet'], best_logXdet_sid=None if not bd else bd['sid'],
                   max_TS=round(max(r['TS'] for r in L), 2), any_pass=any(r['pass_thr'] for r in L))
        if g in EARTH and v.startswith('N2'):
            row['X95_earth_multiple'] = None if not b95 else float('%.3g' % (10 ** b95['logX95'] / EARTH[g]))
            row['Xdet_earth_multiple'] = None if not bd else float('%.3g' % (10 ** bd['logXdet'] / EARTH[g]))
        else:
            row['X95_earth_multiple'] = None; row['Xdet_earth_multiple'] = None
        lim.append(row)
    wcsv('limits_by_planet.csv', lim)
    prim = [r for r in rows if r['primary']]
    summ = dict(N_tests=st['N'], alpha=st['alpha'], n_spectra_with_tests=len(set(r['sid'] for r in prim)),
                n_planets=len(set(r['pl_name'] for r in prim)),
                n_pass_primary=sum(r['pass_thr'] for r in prim))
    for g in GASES:
        P = [x for x in lim if x['gas'] == g and x['primary']]
        v = [x['best_logX95'] for x in P if x['best_logX95'] is not None]
        summ['%s_planets_with_X95' % g] = len(v)
        summ['%s_best_logX95' % g] = min(v) if v else None
        summ['%s_best_planet' % g] = min((x for x in P if x['best_logX95'] is not None), key=lambda x: x['best_logX95'])['pl_name'] if v else None
    if os.path.exists(os.path.join(H, 'work', 'candidates.pkl')):
        c = pickle.load(open(os.path.join(H, 'work', 'candidates.pkl'), 'rb'))
        summ['C4'] = c['c4']; summ['n_candidates'] = sum(v['candidate'] for v in c['screened'])
        json.dump([{k: (v[k] if not isinstance(v[k], (np.floating, np.integer)) else float(v[k])) for k in v} for v in c['screened']],
                  open(os.path.join(OUT, 'screened_passing_tests.json'), 'w'), indent=1, default=str)
    json.dump(summ, open(os.path.join(OUT, 'summary.json'), 'w'), indent=1, default=str)
    print(json.dumps(summ, indent=1, default=str))


if __name__ == '__main__':
    main()
