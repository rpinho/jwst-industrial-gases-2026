"""Candidate screen (FREEZE section 6 (a)-(d)) on stats_survey.pkl, and C4 fake-molecule count."""
import os, sys, pickle, json, re
import numpy as np
H = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(H, 'src'))
import fm, detect


def alt_species(spec, gas, vname):
    """Criterion (c): best chi2 drop from any single other POSEIDON molecule column (best of 3 abundances)."""
    pl = fm.Planet(spec['params'], kind=spec['kind'])
    if spec['kind'] == 'eclipse':
        pl.Ts = detect.eclipse_Ts(spec, pl)
    v = [x for x in detect.variants(pl, spec['kind']) if x[0] == vname][0]
    wl, bw, d, e, seg = spec['wl'], spec['bw'], spec['d'], spec['e'], spec['seg']
    lm = fm.lam_mask_for(wl, bw)
    fam = detect.Family(pl, v[1], v[2], v[3], lm)
    cand, names = [], []
    for k in detect.KNOWN:
        for x, row in zip(detect.KNOWN_X, fam.delta(k, detect.KNOWN_X)):
            cand.append(fm.bin_to(fam.lam, row, wl, bw)); names.append('%s@%g' % (k, x))
    cand = np.array(cand).T
    A, sel = detect.stepwise(detect.legendre_design(wl, seg) / e[:, None], d / e, cand / e[:, None], names, len(wl))
    chi0, _ = detect.chi2_fit(A, d / e)
    f = np.sqrt(max(1.0, chi0 / max(len(wl) - A.shape[1], 1)))
    chi0 /= f ** 2
    o = np.load(fm.CACHE)
    mols = [k[2:] for k in o.files if k.startswith('P_') and k[2:] != gas]
    best = []
    for m in mols:
        dm = fam.delta(m, detect.KNOWN_X)
        b = 0.0
        for row in dm:
            t = fm.bin_to(fam.lam, row, wl, bw)
            if not np.any(t):
                continue
            c2, _ = detect.chi2_fit(np.c_[A, t / e], d / e)
            b = max(b, chi0 - c2 / f ** 2)
        best.append((b, m))
    best.sort(reverse=True)
    return best[:5]


def main():
    st = pickle.load(open(os.path.join(H, 'work', 'stats_survey.pkl'), 'rb'))
    rows = st['rows']
    S = {s['sid']: s for s in pickle.load(open(os.path.join(H, 'work', 'spectra.pkl'), 'rb'))}
    prim = [r for r in rows if r['primary']]
    # C4: fake molecules over threshold
    nf = sum(r['n_fake'] or 0 for r in prim); nover = sum(r['fake_over_thr'] or 0 for r in prim)
    c4 = dict(n_fake_tests=nf, n_fake_over_threshold=nover, expected=st['alpha'] / st['N'] * nf * 1.0)
    passing = [r for r in prim if r['pass_thr']]
    out = []
    for r in passing:
        v = dict(r)
        v['a_pshift0'] = (r['p_shift'] == 0)
        others = [q for q in rows if q['sid'] == r['sid'] and q['gas'] == r['gas'] and not q['primary']]
        v['b_all_variants'] = all(q['pass_thr'] for q in others)
        v['b_detail'] = {q['variant']: (q['TS'], q['cstar']) for q in others}
        try:
            alt = alt_species(S[r['sid']], r['gas'], r['variant'])
        except Exception as ex:
            alt = [(float('nan'), 'error %r' % ex)]
        v['c_alt_top'] = alt
        v['c_no_alt'] = bool(alt and alt[0][0] < 0.5 * r['TS'])
        same = [q for q in prim if q['pl_name'] == r['pl_name'] and q['gas'] == r['gas'] and q['sid'] != r['sid']
                and q['logX95'] is not None and r['logX_hat'] is not None and q['logX95'] < r['logX_hat']]
        v['d_contradicted_by'] = [(q['sid'], q['instrument'], q['logX95']) for q in same]
        v['d_ok'] = not same
        v['candidate'] = v['a_pshift0'] and v['b_all_variants'] and v['c_no_alt'] and v['d_ok']
        out.append(v)
        print(r['sid'], r['pl_name'], r['gas'], 'TS %.1f c* %.1f' % (r['TS'], r['cstar']), 'a', v['a_pshift0'], 'b', v['b_all_variants'],
              'c', v['c_no_alt'], alt[:2], 'd', v['d_ok'], '=> CANDIDATE' if v['candidate'] else '=> rejected', flush=True)
    pickle.dump(dict(c4=c4, screened=out), open(os.path.join(H, 'work', 'candidates.pkl'), 'wb'))
    print('C4', c4)
    print('passing global threshold (primary):', len(passing), ' candidates after (a)-(d):', sum(v['candidate'] for v in out))


if __name__ == '__main__':
    main()
