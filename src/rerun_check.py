"""Fresh-clone check: rerun chosen spectra (all variants) and compare every test with a reference work/res.
python src/rerun_check.py REF_WORK_RES SID [SID ...]"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import sys, pickle, warnings, numpy as np
warnings.filterwarnings('ignore')
H = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(H, 'src'))
import detect, fm
ref_dir, sids = sys.argv[1], sys.argv[2:]
S = {s['sid']: s for s in pickle.load(open(os.path.join(H, 'work', 'spectra.pkl'), 'rb'))}
worst = 0.0; worst_sec = 0.0; n_sec_mc = 0
for sid in sids:
    s = S[sid]
    vn = [v[0] for v in detect.variants(fm.Planet(s['params'], kind=s['kind']), s['kind'])]
    tests = []
    for v in vn:
        tests += detect.run_spectrum(s, gases=list(detect.TARGETS), variant_names=[v])['tests']
    ref = {(t['variant'], t['gas']): t for t in pickle.load(open(os.path.join(ref_dir, sid + '.pkl'), 'rb'))['tests']}
    n = 0
    for t in tests:
        r = ref[(t['variant'], t['gas'])]
        if not t.get('covered'):
            assert not r.get('covered'); continue
        for k in ('TS', 'chi2nu', 'infl'):
            worst = max(worst, abs(t[k] - r[k]))
        assert t['logX95'] == r['logX95'] or (t['logX95'] is None and r['logX95'] is None), (sid, t['gas'], t['logX95'], r['logX95'])
        assert t['known_sel'] == r['known_sel'], (sid, t['gas'])
        if t['null']['n_sim'] == r['null']['n_sim']:  # same draws: must agree to rounding
            for k in ('t0', 'beta'):
                worst = max(worst, abs(t['null'][k] - r['null'][k]))
        else:  # non-primary variant finished before A3 (1e6 draws, now 2e5): Monte Carlo noise only
            assert not t['primary'], (sid, t['gas'])
            n_sec_mc += 1
            for k in ('t0', 'beta'):
                worst_sec = max(worst_sec, abs(t['null'][k] - r['null'][k]))
        worst = max(worst, float(np.max(np.abs(np.asarray(t['TS_fake']) - np.asarray(r['TS_fake'])))) if t.get('TS_fake') is not None else 0)
        n += 1
    print(sid, s['pl_name'], len(vn), 'variants,', n, 'covered tests match; max abs diff so far %.2e' % worst, flush=True)
print('RERUN CHECK DONE, max abs diff %.2e (TS, chi2nu, inflation, fake-molecule TS, nulls with the same draws);'
      ' %d non-primary nulls drawn with 2e5 instead of 1e6 (A3), max |t0|,|beta| diff %.2f' % (worst, n_sec_mc, worst_sec))
