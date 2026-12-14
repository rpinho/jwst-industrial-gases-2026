"""Detection statistic, nulls and limits (FREEZE sections 5-7). Pass 1: per spectrum. Pass 2 (stats.py): global."""
import os, sys, pickle, time
import numpy as np
from numpy.polynomial import legendre
import fm
from opac import TARGETS, KNOWN

LOGX = np.arange(-12, -0.999, 0.25)
XG = 10 ** LOGX
STRETCH = np.array([s for s in np.round(np.arange(-0.30, 0.3001, 0.02), 2) if abs(s) >= 0.04])
KNOWN_X = (1e-6, 1e-4, 1e-2)
N_SIM = 1_000_000
N_SIM_SECONDARY = 200_000  # amendment A3: non-primary variants (criterion (b) only)
TOPK = 2000
SEED = 20261213
MASK_GASES = {'H2O': 1e-3, 'CH4': 1e-5, 'CO2': 1e-5}


def variants(pl, kind):
    small = pl.Rp_e < 1.8
    if small:
        v = [('N2_P0.1', 'N2', 1e4, False), ('N2_P1', 'N2', 1e5, False), ('N2_P0.001', 'N2', 1e2, False), ('H2_P0.1', 'H2', 1e4, False)]
    else:
        v = [('H2_P0.1', 'H2', 1e4, False), ('H2_P1', 'H2', 1e5, False), ('H2_P0.001', 'H2', 1e2, False), ('H2mask_P0.1', 'H2', 1e4, True)]
    return v  # first is primary


def eclipse_Ts(spec, pl):
    tb = spec.get('tb')
    if tb is not None and np.any(np.isfinite(tb)):
        return float(np.nanmedian(tb))
    lam = spec['wl']; k2 = (pl.Rp / pl.Rs) ** 2
    ratio = np.clip(spec['d'] / k2, 1e-12, None) * fm.planck(lam, pl.Teff)
    x = fm.hP * fm.cL / (lam * 1e-6 * fm.kB)
    T = x / np.log1p(2 * fm.hP * fm.cL ** 2 / (lam * 1e-6) ** 5 / ratio)
    return float(np.nanmedian(T))


class Unbound(Exception):
    pass


class Family:
    """Native-grid templates for one atmosphere setting; tau linear in X so all X are cheap."""

    def __init__(self, pl, bg, Pc, mask, lam_mask):
        self.pl, self.bg, self.Pc, self.lm = pl, bg, Pc, lam_mask
        self.base_gases = dict(MASK_GASES) if mask else {}
        self.lam = 1e4 / fm.nu()[lam_mask]
        P, r, Tp, kap = fm.atmosphere_kappa(pl, bg, Pc, self.base_gases, lam_mask)
        if not np.all(np.isfinite(r)):
            raise Unbound('hydrostatic radius diverges (atmosphere unbound for this background)')
        self.P, self.r, self.Tp, self.kap0 = P, r, Tp, kap
        self.n = P / (fm.kB * Tp)
        self.Tkey = int(round(float(np.median(Tp))))
        self.base = self._spec(kap)

    def _spec(self, kap):
        with np.errstate(all='ignore'):
            if self.pl.kind == 'eclipse':
                s = fm.eclipse_depth(self.pl, self.P, self.r, self.Tp, kap, self.lam)
            else:
                s = fm.transit_depth(self.pl, self.r, kap)
        assert np.all(np.isfinite(s))
        return s

    def delta(self, sp, X):
        sig = fm.sigma(sp, self.Tkey)[self.lm]
        dk = np.outer(self.n, sig)
        X = np.atleast_1d(X)
        if self.pl.kind == 'eclipse':
            return np.array([self._spec(self.kap0 + x * dk) - self.base for x in X])
        # transmission: tau is linear in X, so the path matrix is applied once (identical result, faster)
        Pm = fm._pathmat(tuple(np.round(self.r, 3)))
        with np.errstate(all='ignore'):
            tau0 = Pm @ self.kap0; tau1 = Pm @ dk
        r = self.r; rb = np.r_[r, r[-1] + (r[-1] - r[-2])]
        dA = np.pi * (rb[1:] ** 2 - rb[:-1] ** 2)
        norm = np.pi * self.pl.Rs ** 2
        out = []
        for x in X:
            area = np.pi * r[0] ** 2 + (dA[:, None] * (1 - np.exp(-(tau0 + x * tau1)))).sum(0)
            sp_ = area / norm
            assert np.all(np.isfinite(sp_))
            out.append(sp_ - self.base)
        return np.array(out)


def legendre_design(wl, seg):
    cols = []
    for s in np.unique(seg):
        m = seg == s; ns = m.sum()
        order = 0 if ns < 4 else min(3, ns - 4)
        x = wl[m]; x = (2 * (x - x.min()) / max(x.max() - x.min(), 1e-9)) - 1 if ns > 1 else np.zeros(ns)
        for k in range(order + 1):
            c = np.zeros(len(wl)); c[m] = legendre.legval(x, [0] * k + [1]); cols.append(c)
    return np.array(cols).T


def chi2_fit(A, y):
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    r = y - A @ c
    return float(r @ r), A @ c


def stepwise(Bw, y, cand, names, n):
    """Forward selection by Delta BIC < -10, at most floor(n/5) columns (whitened inputs)."""
    sel = []
    chi, _ = chi2_fit(Bw, y)
    A = Bw
    kmax = n // 5
    while len(sel) < kmax:
        best = None
        for j in range(cand.shape[1]):
            if j in sel or not np.any(cand[:, j]):
                continue
            c2, _ = chi2_fit(np.c_[A, cand[:, j]], y)
            if best is None or c2 < best[0]:
                best = (c2, j)
        if best is None or best[0] - chi + np.log(n) >= -10:
            break
        chi = best[0]; sel.append(best[1]); A = np.c_[A, cand[:, best[1]]]
    return A, [names[j] for j in sel]


def orth_complement_projector(A):
    Q, _ = np.linalg.qr(A)
    return lambda v: v - Q @ (Q.T @ v)


def null_tail(G, rng, nsim=None):
    """Monte Carlo of TS under H0 with z ~ N(0, G). Returns sorted top-K and tail fit."""
    w, V = np.linalg.eigh(G)
    w = np.clip(w, 0, None)
    L = V * np.sqrt(w)
    dg = np.diag(G)
    nsim = nsim or N_SIM
    top = np.empty(0); zero_frac = 0; done = 0
    while done < nsim:
        m = min(50_000, nsim - done)
        z = rng.standard_normal((m, len(w))) @ L.T
        ts = np.maximum(0, (2 * z - dg).max(1))
        zero_frac += (ts <= 0).sum()
        top = np.sort(np.r_[top, np.partition(ts, -TOPK)[-TOPK:]])[-TOPK:]
        done += m
    t0 = top[-1000]; beta = max(np.mean(top[-1000:] - t0), 1e-6)  # exponential MLE over the top 1000 (p0 = 1000/nsim)
    return dict(top=top.astype(np.float32), t0=float(t0), beta=float(beta), p0=1000 / nsim, n_sim=nsim,
                frac_zero=zero_frac / nsim)


def scan(ry, U):
    dg = (U * U).sum(1)
    D = 2 * U @ ry - dg
    return D, dg


def run_spectrum(spec, gases=TARGETS, control_mode=False, nsim=None, variant_names=None):
    global N_SIM
    if nsim:
        N_SIM = nsim
    out = dict(sid=spec['sid'], pl_name=spec['pl_name'], kind=spec['kind'], instrument=spec['instrument'], tests=[], skipped=None)
    wl, bw, d, e, seg = spec['wl'], spec['bw'], spec['d'], spec['e'], spec['seg']
    n = len(wl)
    if n < 5:
        out['skipped'] = 'n<5'; return out
    try:
        pl = fm.Planet(spec['params'], kind=spec['kind'])
        if not (np.isfinite(pl.Rp) and np.isfinite(pl.Rs) and np.isfinite(pl.T) and np.isfinite(pl.Teff)):
            out['skipped'] = 'missing planet parameters'; return out
        if spec['kind'] == 'eclipse':
            pl.Ts = eclipse_Ts(spec, pl)
            if not np.isfinite(pl.Ts):
                out['skipped'] = 'no brightness temperature'; return out
    except Exception as ex:
        out['skipped'] = 'planet: %r' % ex; return out
    out.update(Rp_e=pl.Rp_e, T=pl.T, g=pl.g0, mass_flag=pl.mass_flag, Ts=pl.Ts)
    lm = fm.lam_mask_for(wl, bw)
    Bpoly = legendre_design(wl, seg)
    rng = np.random.default_rng(SEED + int(spec['sid'][1:]))
    vlist = variants(pl, spec['kind'])
    prim_name = vlist[0][0]
    if variant_names:
        vlist = [v for v in vlist if v[0] in variant_names]
    for vi, (vname, bg, Pc, mask) in enumerate(vlist):
        is_prim = (vname == prim_name)
        try:
            fam = Family(pl, bg, Pc, mask, lm)
        except Unbound as ex:
            for g in gases:
                out['tests'].append(dict(variant=vname, primary=is_prim, gas=g, n=n, covered=False, unbound=True,
                                         skip_reason=str(ex), cov_bins=0, known_sel=[], chi2nu=float('nan'), infl=float('nan'),
                                         maxdepth_ppm=0.0))
            continue
        # known-gas candidate columns (binned)
        known = [k for k in KNOWN if not (control_mode and k in gases)]
        cand, cnames = [], []
        for k in known:
            dk = fam.delta(k, KNOWN_X)
            for x, row in zip(KNOWN_X, dk):
                cand.append(fm.bin_to(fam.lam, row, wl, bw)); cnames.append('%s@%g' % (k, x))
        cand = np.array(cand).T
        y0 = d / e
        A, sel = stepwise(Bpoly / e[:, None], y0, cand / e[:, None], cnames, n)
        chi0, fit = chi2_fit(A, y0)
        dof = max(n - A.shape[1], 1)
        f = float(np.sqrt(max(1.0, chi0 / dof)))
        se = e * f
        Aw = A / f  # same columns, whitened with inflated errors (scaling irrelevant for span)
        R = orth_complement_projector(Aw)
        ry = R(d / se)
        for g in gases:
            nat = fam.delta(g, XG)  # (nX, nnu)
            T = np.array([fm.bin_to(fam.lam, row, wl, bw) for row in nat])
            cov_bins = int((np.abs(T[-1]) > 1e-9).sum())
            rec = dict(variant=vname, primary=is_prim, gas=g, n=n, chi2nu=chi0 / dof, infl=f, known_sel=sel,
                       cov_bins=cov_bins, maxdepth_ppm=float(np.abs(T[-1]).max() * 1e6))
            if cov_bins < 2:
                rec['covered'] = False; out['tests'].append(rec); continue
            rec['covered'] = True
            U = np.array([R(t / se) for t in T])
            D, dg = scan(ry, U)
            TS = float(max(0.0, D.max())); ih = int(np.argmax(D))
            chi = float(ry @ ry) - D  # chi2(X) up to a constant; chi2(0) == ry.ry
            ib = int(np.argmin(chi))
            x95 = None
            for j in range(ib, len(XG)):
                if chi[j] - chi[ib] >= 2.71:
                    x95 = float(XG[j]); break
            # matched filter on the best shape (or the largest-|u| shape if TS == 0)
            js = ih if TS > 0 else int(np.argmax(dg))
            a = float(U[js] @ ry); TSA = max(0.0, a) ** 2 / max(dg[js], 1e-300)
            G = U @ U.T
            rec.update(TS=TS, logX_hat=float(LOGX[ih]) if TS > 0 else None, logX95=None if x95 is None else float(np.log10(x95)),
                       TS_A=TSA, dg=dg.astype(np.float32), G=G.astype(np.float32), chi_profile=(chi - chi[ib]).astype(np.float32))
            if is_prim or not control_mode:
                rec['null'] = null_tail(G, rng, N_SIM if is_prim else N_SIM_SECONDARY)
            # fake molecules (stretched templates), primary variant only
            if is_prim:
                fts = []
                for s in STRETCH:
                    Tf = np.array([fm.bin_to(fam.lam, row, wl, bw, stretch=s) for row in nat])
                    Uf = np.array([R(t / se) for t in Tf])
                    Df, _ = scan(ry, Uf)
                    fts.append(float(max(0.0, Df.max())))
                rec['TS_fake'] = np.array(fts, np.float32)
            out['tests'].append(rec)
    return out


if __name__ == '__main__':
    pass
