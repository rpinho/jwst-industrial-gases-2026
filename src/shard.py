"""One shard of the survey, no pool: python shard.py K N. Checkpoints per (spectrum, variant) so a kill by the
machine's memory guard loses at most one variant; merges into work/res/<sid>.pkl when all variants are done."""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import sys, time, pickle, warnings
warnings.filterwarnings('ignore')
H = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(H, 'src'))
import detect, fm
K, N = int(sys.argv[1]), int(sys.argv[2])
S = pickle.load(open(os.path.join(H, 'work', 'spectra.pkl'), 'rb'))
out = os.path.join(H, 'work', 'res'); part = os.path.join(H, 'work', 'res_part')
os.makedirs(part, exist_ok=True)


def save(o, f):
    pickle.dump(o, open(f + '.tmp%d' % K, 'wb')); os.replace(f + '.tmp%d' % K, f)


order = sorted(range(len(S)), key=lambda i: len(S[i]['wl']))  # small first: most spectra finish early
remaining = [i for i in order if not os.path.exists(os.path.join(out, S[i]['sid'] + '.pkl'))]
for j, i in enumerate(remaining):
    if j % N != K:
        continue
    s = S[i]
    f = os.path.join(out, s['sid'] + '.pkl')
    if os.path.exists(f):
        continue
    t = time.time()
    try:
        pl = fm.Planet(s['params'], kind=s['kind'])
        vnames = [v[0] for v in detect.variants(pl, s['kind'])]
    except Exception:
        vnames = []
    if len(s['wl']) < 5 or not vnames:
        save(detect.run_spectrum(s, gases=list(detect.TARGETS)), f)
        print(time.strftime('%H:%M:%S'), s['sid'], 'ok (skipped/short)', flush=True); continue
    parts = []
    for v in vnames:
        pf = os.path.join(part, '%s__%s.pkl' % (s['sid'], v))
        if not os.path.exists(pf):
            try:
                save(detect.run_spectrum(s, gases=list(detect.TARGETS), variant_names=[v]), pf)
            except Exception as ex:  # never loop on a deterministic error: record it and move on
                import traceback
                save(dict(sid=s['sid'], pl_name=s['pl_name'], kind=s['kind'], instrument=s['instrument'], skipped=None,
                          tests=[], error='%s: %s' % (v, traceback.format_exc()[-600:])), pf)
                print('ERROR', s['sid'], v, repr(ex), flush=True)
        parts.append(pickle.load(open(pf, 'rb')))
    o = parts[0]
    for p in parts[1:]:
        o['tests'] += p['tests']
        if p.get('error'):
            o.setdefault('errors', []).append(p['error'])
    if o.get('skipped') is None:
        # primary flag: run_spectrum marks the first variant of each call as primary; keep only vnames[0]
        for tr in o['tests']:
            tr['primary'] = (tr['variant'] == vnames[0])
    save(o, f)
    print(time.strftime('%H:%M:%S'), s['sid'], 'ok %.0fs' % (time.time() - t), o.get('skipped') or '', flush=True)
print('SHARD DONE', K, flush=True)
