"""Independent second implementation of FREEZE sections 5-6 (primary variant only).
Written from FREEZE.md + FREEZE_AMENDMENTS.md only; uses src/fm.py for the forward model.
Run: OMP_NUM_THREADS=1 .venv/bin/python indep/check.py
"""
import os, sys, pickle, json
import numpy as np
from numpy.polynomial import legendre

LANE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(LANE, 'src'))
import fm  # noqa: E402

KNOWN = ['H2O', 'CH4', 'CO2', 'CO', 'SO2', 'NH3', 'H2S', 'HCN', 'C2H2', 'OCS']
KNOWN_X = [1e-6, 1e-4, 1e-2]
LOGX = np.arange(-12, -1 + 1e-9, 0.25)
PC_PA = 0.1 * 1e5  # primary cloud deck 0.1 bar, in Pa (fm.P_TOP is in Pa)
ALPHA, NTEST = 0.01, 1800
NSIM, P0 = 1_000_000, 1e-3
CASES = [('S003', 'CO2', ['CO2']), ('S010', 'CO2', ['CO2']), ('S043', 'SO2', ['SO2']),
         ('S043', 'SF6', []), ('S043', 'CFC12', []), ('S152', 'NO2', []), ('S152', 'CF4', [])]


class Templates:
    def __init__(self, s):
        self.s = s
        self.bg = 'H2' if float(s['params']['pl_rade']) >= 1.8 else 'N2'
        self.pl = fm.Planet(s['params'], kind=s['kind'])
        self.mask = fm.lam_mask_for(s['wl'], s['bw'])
        self.lam = 1e4 / fm.nu()[self.mask]
        self.base = fm.native_spectrum(self.pl, self.bg, PC_PA, {}, self.mask)
        self._c = {}

    def t(self, gas, X):
        k = (gas, float(X))
        if k not in self._c:
            m = fm.native_spectrum(self.pl, self.bg, PC_PA, {gas: X}, self.mask)
            self._c[k] = fm.bin_to(self.lam, m - self.base, self.s['wl'], self.s['bw'])
        return self._c[k]


def legendre_cols(wl, seg):
    cols = []
    for sg in np.unique(seg):
        idx = np.where(seg == sg)[0]
        n = len(idx)
        order = 0 if n < 4 else min(3, n - 4)  # n >= (order+1) + 3
        x = wl[idx]
        x = 2 * (x - x.min()) / (x.max() - x.min()) - 1 if n > 1 else np.zeros(n)
        for o in range(order + 1):
            c = np.zeros(len(wl)); c[idx] = legendre.legval(x, np.eye(order + 1)[o]); cols.append(c)
    return np.array(cols).T


def chi2_fit(y, B, sig):
    A = B / sig[:, None]; b = y / sig
    c, *_ = np.linalg.lstsq(A, b, rcond=None)
    return float(((b - A @ c) ** 2).sum())


def stepwise(d, sig, L, cand):
    n = len(d); maxcols = n // 5
    B = L.copy(); chosen = []
    cur = chi2_fit(d, B, sig)
    names = list(cand)
    while len(chosen) < maxcols and names:
        best = None
        for nm in names:
            c2 = chi2_fit(d, np.column_stack([B, cand[nm]]), sig)
            if best is None or c2 < best[1]:
                best = (nm, c2)
        dbic = best[1] - cur + np.log(n)
        if dbic < -10:
            chosen.append((best[0], round(dbic, 2))); B = np.column_stack([B, cand[best[0]]]); cur = best[1]
            names.remove(best[0])
        else:
            break
    return B, chosen, cur


def run_case(T, target, drop, rng):
    s = T.s
    d, e, wl, seg = s['d'], s['e'], s['wl'], s['seg']
    n = len(d)
    L = legendre_cols(wl, seg)
    cand = {}
    for g in KNOWN:
        if g in drop or g == target:
            continue
        for X in KNOWN_X:
            t = T.t(g, X)
            if np.any(np.abs(t) > 0):
                cand[f'{g}@{X:.0e}'] = t
    B, chosen, chi2b = stepwise(d, e, L, cand)
    p = np.linalg.matrix_rank(B / e[:, None])
    chi2nu = chi2b / (n - p)
    infl = np.sqrt(max(1.0, chi2nu))
    sig = e * infl
    # whitened projection onto complement of B
    A = B / sig[:, None]
    Q, _ = np.linalg.qr(A)
    Q = Q[:, :p] if np.linalg.matrix_rank(A) == A.shape[1] else np.linalg.svd(A, full_matrices=False)[0][:, :p]
    proj = lambda v: v - Q @ (Q.T @ v)
    r = proj(d / sig)
    U = np.array([proj(T.t(target, 10 ** lx) / sig) for lx in LOGX])  # K x n
    uu = (U ** 2).sum(1)
    dchi = 2 * U @ r - uu  # chi2(0) - chi2(X)
    TS = max(0.0, float(dchi.max()))
    k = int(np.argmax(dchi))
    logXhat = float(LOGX[k]) if dchi[k] > 0 else None
    # limit: chi2(X) - min chi2 >= 2.71 above X_hat (min includes X=0)
    chi2rel = -dchi  # chi2(X) - chi2(0)
    cmin = min(0.0, float(chi2rel.min()))
    start = k if logXhat is not None else 0
    logX95 = None
    for j in range(start, len(LOGX)):
        if LOGX[j] <= -1 + 1e-9 and chi2rel[j] - cmin >= 2.71:
            logX95 = float(LOGX[j]); break
    # null MC: z = U r_sim, r_sim ~ N(0, M) -> z ~ N(0, U U^T)
    G = U @ U.T
    w, V = np.linalg.eigh(G); w = np.clip(w, 0, None)
    Lg = V * np.sqrt(w)
    ts = np.empty(NSIM); ch = 100_000
    for i in range(0, NSIM, ch):
        z = rng.standard_normal((ch, len(w))) @ Lg.T
        ts[i:i + ch] = np.maximum(0, (2 * z - uu).max(1))
    ts_sorted = np.sort(ts)[::-1]
    ntail = int(round(P0 * NSIM))
    t0 = ts_sorted[ntail - 1]
    beta = float((ts_sorted[:ntail] - t0).mean())
    cstar = t0 + beta * np.log(P0 / (ALPHA / NTEST))
    p_emp = (1 + (ts >= TS).sum()) / (1 + NSIM)
    p_loc = p_emp if TS < t0 else P0 * np.exp(-(TS - t0) / beta)
    frac0 = float((ts == 0).mean())
    return dict(sid=s['sid'], target=target, n=n, nseg=len(np.unique(seg)), ncol_B=int(B.shape[1]),
                known=chosen, chi2nu=round(chi2nu, 3), infl=round(infl, 4), TS=round(TS, 3),
                logXhat=logXhat, logX95=logX95, p_local=float(p_loc), t0=round(float(t0), 3),
                beta=round(beta, 3), cstar=round(float(cstar), 3), frac_TS0_null=round(frac0, 4),
                pass_=bool(TS > cstar), max_template_ppm_at_X0p1=float(np.abs(T.t(target, 0.1)).max() * 1e6))


def main():
    S = {s['sid']: s for s in pickle.load(open(os.path.join(LANE, 'work', 'spectra.pkl'), 'rb'))}
    rng = np.random.default_rng(20261213)
    Tc = {}; out = []
    for sid, tgt, drop in CASES:
        if sid not in Tc:
            Tc[sid] = Templates(S[sid])
        res = run_case(Tc[sid], tgt, drop, rng)
        print(json.dumps(res), flush=True)
        out.append(res)
    json.dump(out, open(os.path.join(LANE, 'indep', 'results.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
