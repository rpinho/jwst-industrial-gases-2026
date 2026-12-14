"""Parallel pass-1 runner. usage: run.py survey|controls [--workers 4]"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import sys, pickle, time, traceback, warnings
from multiprocessing import Pool
warnings.filterwarnings('ignore')
H = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(H, 'src'))
import detect

S = None


def _load():
    global S
    if S is None:
        S = {s['sid']: s for s in pickle.load(open(os.path.join(H, 'work', 'spectra.pkl'), 'rb'))}
    return S


def job(args):
    sid, gases, control, outdir = args
    _load()
    f = os.path.join(outdir, sid + ('_' + '-'.join(gases) if control else '') + '.pkl')
    if os.path.exists(f):
        return sid, 'cached'
    t = time.time()
    try:
        o = detect.run_spectrum(S[sid], gases=gases, control_mode=control)
    except Exception:
        return sid, 'ERROR ' + traceback.format_exc()[-400:].replace(chr(10), ' | ')
    pickle.dump(o, open(f + '.tmp', 'wb')); os.replace(f + '.tmp', f)
    return sid, 'ok %.0fs %s' % (time.time() - t, o.get('skipped') or '')


CONTROLS = [  # (planet, gas): C1 then C2
    ('WASP-39 b', 'CO2'), ('WASP-39 b', 'SO2'), ('WASP-39 b', 'H2O'), ('WASP-80 b', 'CH4'), ('K2-18 b', 'CH4'), ('WASP-80 b', 'H2O'),
]


def main():
    global S
    mode = sys.argv[1]
    nw = int(sys.argv[sys.argv.index('--workers') + 1]) if '--workers' in sys.argv else 4
    S = {s['sid']: s for s in pickle.load(open(os.path.join(H, 'work', 'spectra.pkl'), 'rb'))}
    if mode == 'controls':
        outdir = os.path.join(H, 'work', 'controls'); os.makedirs(outdir, exist_ok=True)
        jobs = [(sid, [g], True, outdir) for (p, g) in CONTROLS for sid, s in S.items() if s['pl_name'] == p and len(s['wl']) >= 5]
    else:
        outdir = os.path.join(H, 'work', 'res'); os.makedirs(outdir, exist_ok=True)
        jobs = [(sid, list(detect.TARGETS), False, outdir) for sid in S]
        jobs.sort(key=lambda j: -len(S[j[0]]['wl']))
        if '--reverse' in sys.argv:
            jobs = jobs[::-1]
        jobs = [j for j in jobs if not os.path.exists(os.path.join(outdir, j[0] + '.pkl'))]
    print(len(jobs), 'jobs', flush=True)
    with Pool(nw) as p:
        for sid, msg in p.imap_unordered(job, jobs):
            print(time.strftime('%H:%M:%S'), sid, msg, flush=True)
    print('DONE', flush=True)


if __name__ == '__main__':
    main()
