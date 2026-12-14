"""Isothermal transmission / simple emission forward model (FREEZE section 4). SI units throughout."""
import functools, os
import numpy as np
from opac import CACHE, TGRID, XSC, read_xsc, read_nf3, xsc_on_grid, H as HOME

kB = 1.380649e-23; amu = 1.66053907e-27; hP = 6.62607015e-34; cL = 2.99792458e8
RE, RS, ME = 6.371e6, 6.957e8, 5.9722e24
G = 6.674e-11
NLAY = 120
P_TOP = 1e-8 * 1e5  # Pa


class _Lazy(dict):
    """Load opacity arrays from the npz on first use only (keeps worker memory small)."""
    def __init__(self):
        super().__init__(); self._z = np.load(CACHE)
    def __getitem__(self, k):
        if not dict.__contains__(self, k):
            dict.__setitem__(self, k, self._z[k])
        return dict.__getitem__(self, k)


@functools.lru_cache(1)
def _cache():
    return _Lazy()


def nu():
    return _cache()['nu']


@functools.lru_cache(64)
def sigma(species, T):
    """Cross-section [m^2/molecule] on the nu grid at temperature T (rounded to 1 K by caller)."""
    c = _cache()
    if species in XSC or species == 'NF3':
        p = os.path.join(HOME, 'data', 'xsec')
        sets = read_nf3(os.path.join(p, 'nf3', 'nf3.txt')) if species == 'NF3' else _xsc_sets(species)
        s, _ = xsc_on_grid(sets, c['nu'], T)
        return s * 1e-4  # cm^2 -> m^2
    L = c['P_' + species]
    Tc = np.clip(T, TGRID[0], TGRID[-1])
    j = int(np.clip(np.searchsorted(TGRID, Tc) - 1, 0, len(TGRID) - 2))
    w = (Tc - TGRID[j]) / (TGRID[j + 1] - TGRID[j])
    ls = (1 - w) * L[j].astype(float) + w * L[j + 1].astype(float)
    return 10 ** ls


@functools.lru_cache(8)
def _xsc_sets(species):
    """Parsed HITRAN xsc sets, cached to work/xsc_<species>.npz (parsing the text takes seconds per restart)."""
    c = os.path.join(HOME, 'work', 'xsc_%s.npz' % species)
    if os.path.exists(c):
        z = np.load(c)
        return tuple((float(z['T'][i]), float(z['P'][i]), z['nu%d' % i], z['s%d' % i]) for i in range(len(z['T'])))
    sets = read_xsc(os.path.join(HOME, 'data', 'xsec', XSC[species]))
    kw = {'T': np.array([x[0] for x in sets]), 'P': np.array([x[1] for x in sets])}
    for i, x in enumerate(sets):
        kw['nu%d' % i] = x[2]; kw['s%d' % i] = x[3]
    np.savez(c + '.tmp.npz', **kw); os.replace(c + '.tmp.npz', c)
    return tuple(sets)


def xsc_used(species, T):
    sets = read_nf3(os.path.join(HOME, 'data', 'xsec', 'nf3', 'nf3.txt')) if species == 'NF3' else _xsc_sets(species)
    return xsc_on_grid(sets, _cache()['nu'], T)[1]


@functools.lru_cache(16)
def cia(pair, T):
    c = _cache()
    L = c['CIA_' + pair]; Tg = c['CIAT_' + pair]
    Tc = np.clip(T, Tg[0], Tg[-1])
    j = int(np.clip(np.searchsorted(Tg, Tc) - 1, 0, len(Tg) - 2))
    w = (Tc - Tg[j]) / (Tg[j + 1] - Tg[j])
    ls = (1 - w) * L[j].astype(float) + w * L[j + 1].astype(float)
    out = 10 ** ls
    out[ls < -90] = 0
    return out  # m^5


def rayleigh(bg, lam_um):
    lA = lam_um * 1e4
    h2 = (8.14e-13 / lA ** 4 + 1.28e-6 / lA ** 6 + 1.61 / lA ** 8) * 1e-4
    if bg == 'H2':
        return 0.85 * h2 + 0.15 * 0.1 * h2
    return 5.1e-31 * (0.532 / lam_um) ** 4  # N2, m^2


class Planet:
    def __init__(self, p, kind='transmission', Ts=None):
        f = lambda k: float(p[k]) if p.get(k) not in (None, '', 'null') else np.nan
        self.name = p.get('pl_name', '?')
        self.Rp_e = f('pl_rade'); self.Rs = f('st_rad') * RS; self.Teff = f('st_teff')
        M = f('pl_bmasse'); self.mass_flag = ''
        if not np.isfinite(M):
            M = self.Rp_e ** 3.7 if self.Rp_e < 1.5 else 2.7 * self.Rp_e ** 1.3
            self.mass_flag = 'M-R'
        self.M_e = M
        T = f('pl_eqt')
        if not np.isfinite(T):
            T = self.Teff * np.sqrt(f('st_rad') * RS / (2 * f('pl_orbsmax') * 1.495978707e11))
        self.T = T
        self.Rp = self.Rp_e * RE
        self.g0 = G * M * ME / self.Rp ** 2
        self.kind = kind; self.Ts = Ts


def atmosphere_kappa(pl, bg, Pc, gases, lam_mask, T=None):
    """Return P (Pa), r (m), T profile and kappa[layer, nu] (m^-1) for nu-subset lam_mask."""
    T0 = pl.T if T is None else T
    P = np.logspace(np.log10(Pc), np.log10(P_TOP), NLAY)
    mu = 2.33 if bg == 'H2' else 28.0
    if pl.kind == 'eclipse':
        Tp = np.maximum(pl.Ts * (P / Pc) ** 0.19, pl.Ts / 2 ** 0.25)
    else:
        Tp = np.full(NLAY, T0)
    # hypsometric altitude with g(r)
    r = np.empty(NLAY); r[0] = pl.Rp
    for i in range(1, NLAY):
        Tm = 0.5 * (Tp[i] + Tp[i - 1])
        g = pl.g0 * (pl.Rp / r[i - 1]) ** 2
        Hs = kB * Tm / (mu * amu * g)
        r[i] = r[i - 1] + Hs * np.log(P[i - 1] / P[i])
    n = P / (kB * Tp)
    nug = nu()[lam_mask]; lam = 1e4 / nug
    kap = np.zeros((NLAY, len(nug)))
    Tkey = int(round(float(np.median(Tp))))
    # background
    if bg == 'H2':
        cH = cia('H2-H2', Tkey)[lam_mask] * 0.85 ** 2 + cia('H2-He', Tkey)[lam_mask] * 0.85 * 0.15
    else:
        cH = cia('N2-N2', Tkey)[lam_mask]
    kap += np.outer(n ** 2, cH) + np.outer(n, rayleigh(bg, lam))
    for sp, X in gases.items():
        if X > 0:
            kap += np.outer(n * X, sigma(sp, Tkey)[lam_mask])
    return P, r, Tp, kap


@functools.lru_cache(32)
def _pathmat(rkey):
    r = np.array(rkey)
    N = len(r)
    rb = np.r_[r, r[-1] + (r[-1] - r[-2])]
    Pm = np.zeros((N, N))
    for j in range(N):
        b = r[j]
        s_lo = np.sqrt(np.clip(rb[j:N] ** 2 - b ** 2, 0, None))
        s_hi = np.sqrt(np.clip(rb[j + 1:N + 1] ** 2 - b ** 2, 0, None))
        Pm[j, j:N] = 2 * (s_hi - s_lo)
    return Pm


def transit_depth(pl, r, kap):
    Pm = _pathmat(tuple(np.round(r, 3)))
    tau = Pm @ kap  # (impact j, nu)
    rb = np.r_[r, r[-1] + (r[-1] - r[-2])]
    dA = np.pi * (rb[1:] ** 2 - rb[:-1] ** 2)
    area = np.pi * r[0] ** 2 + (dA[:, None] * (1 - np.exp(-tau))).sum(0)
    return area / (np.pi * pl.Rs ** 2)


def planck(lam_um, T):
    lam = lam_um * 1e-6
    x = np.clip(hP * cL / (lam * kB * T), 1e-8, 700)
    return 2 * hP * cL ** 2 / lam ** 5 / np.expm1(x)


def eclipse_depth(pl, P, r, Tp, kap, lam):
    dz = np.diff(r)
    km = 0.5 * (kap[1:] + kap[:-1])
    dtau = km * dz[:, None]  # layer i between i and i+1
    tau_above = np.cumsum(dtau[::-1], 0)[::-1]  # optical depth from top down to bottom of layer i
    tau_top = np.vstack([tau_above[1:], np.zeros((1, kap.shape[1]))])
    mu = 1 / 1.66
    Tl = 0.5 * (Tp[1:] + Tp[:-1])
    I = planck(lam, pl.Ts) * np.exp(-tau_above[0] / mu)
    I = I + (planck(lam[None, :], Tl[:, None]) * (np.exp(-tau_top / mu) - np.exp(-tau_above / mu))).sum(0)
    return (pl.Rp / pl.Rs) ** 2 * I / planck(lam, pl.Teff)


def native_spectrum(pl, bg, Pc, gases, lam_mask):
    P, r, Tp, kap = atmosphere_kappa(pl, bg, Pc, gases, lam_mask)
    lam = 1e4 / nu()[lam_mask]
    if pl.kind == 'eclipse':
        return eclipse_depth(pl, P, r, Tp, kap, lam)
    return transit_depth(pl, r, kap)


def bin_to(lam_native, model, wl, bw, stretch=0.0):
    """Average native model over each bin [wl-bw/2, wl+bw/2]; stretch evaluates model at lambda/(1+s)."""
    lam_e = lam_native * (1 + stretch)
    if lam_e[0] > lam_e[-1] and np.all(np.diff(lam_e[:3]) < 0):
        le = lam_e[::-1]; me = model[::-1]  # native grid is uniform in nu: lambda strictly decreasing
    else:
        o = np.argsort(lam_e); le = lam_e[o]; me = model[o]
    cs = np.r_[0, np.cumsum(0.5 * (me[1:] + me[:-1]) * np.diff(le))]
    lo = np.clip(wl - bw / 2, le[0], le[-1]); hi = np.clip(wl + bw / 2, le[0], le[-1])
    def F(x):
        return np.interp(x, le, cs)
    out = np.where(hi - lo > 1e-12, (F(hi) - F(lo)) / np.maximum(hi - lo, 1e-12), np.interp(wl, le, me))
    return out


def lam_mask_for(wl, bw, pad=0.35):
    lam = 1e4 / nu()
    lo = (wl - bw / 2).min() / (1 + pad); hi = (wl + bw / 2).max() * (1 + pad)
    return (lam >= lo) & (lam <= hi)
