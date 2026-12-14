"""Opacity cache: cross-sections on a ln(nu)-uniform grid at R=10,000, 0.5-13 um (FREEZE section 3)."""
import os, re, sys
import numpy as np

H = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# POSEIDON opacity database v1.3 (Zenodo 19595136): Opacity_database_v1.3.hdf5 and the CIA file
PDB = os.environ.get('POSEIDON_OPACITY_DIR', os.path.join(H, 'data', 'poseidon', 'opacity')) + '/'
CACHE = os.path.join(H, 'work', 'opac.npz')
R = 10000.0
NU_MIN, NU_MAX = 1e4 / 13.0, 1e4 / 0.5
TGRID = np.array([100., 200., 300., 400., 500., 600., 700., 800., 900., 1000., 1200., 1400., 1600., 1800., 2000., 2500., 3000., 3500.])
TARGETS = ['NO2', 'CFC11', 'CFC12', 'CF4', 'NF3', 'SF6']
KNOWN = ['H2O', 'CH4', 'CO2', 'CO', 'SO2', 'NH3', 'H2S', 'HCN', 'C2H2', 'OCS']
XSC = {'CFC11': 'CFC-11_IR00.xsc', 'CFC12': 'CFC-12_IR00.xsc', 'CF4': 'CFC-14_IR01.xsc', 'SF6': 'SF6_IR00.xsc'}


def nu_grid():
    n = int(np.floor(np.log(NU_MAX / NU_MIN) * R)) + 1
    return NU_MIN * np.exp(np.arange(n) / R)


def read_xsc(path):
    """HITRAN xsc: header lines then 10 values per line; returns list of (T, P_torr, nu, sigma)."""
    sets = []
    with open(path) as f:
        lines = f.read().splitlines()
    i = 0
    while i < len(lines):
        h = lines[i]
        if not h.strip():
            i += 1; continue
        # header: name(20) numin(10) numax(10) npts(7) T(7) P(6) maxsig(10) res(5) ...
        numin, numax, npts, T, P = float(h[20:30]), float(h[30:40]), int(h[40:47]), float(h[47:54]), float(h[54:60])
        vals = []
        i += 1
        while len(vals) < npts:
            vals += [float(x) for x in lines[i].split()]
            i += 1
        sig = np.array(vals[:npts])
        nu = np.linspace(numin, numax, npts)
        sets.append((T, P, nu, sig))
    return sets


def read_nf3(path, nsig=3.0):
    """Totterdill 2016 supplement: the file holds NF3 then CFC-115; read NF3 only (stop at the second header).
    Measurement noise (negative values exist) is zeroed below nsig x the noise RMS measured in 1600-1750 cm-1,
    where NF3 has no band, so the noise floor cannot act as continuum opacity (amendment A2)."""
    nu, s = [], []
    started = False
    for l in open(path):
        if 'CFC-115' in l and 'IR Absorption Spectrum' in l:
            break
        p = l.split()
        if len(p) == 2:
            try:
                nu.append(float(p[0])); s.append(float(p[1])); started = True
            except ValueError:
                pass
    nu, s = np.array(nu), np.array(s)
    q = (nu > 1600) & (nu < 1750)
    rms = float(np.sqrt(np.mean(s[q] ** 2)))
    s = np.where(s > nsig * rms, s, 0.0)
    return [(296.0, 760.0, nu, s)]


def xsc_on_grid(sets, nug, T):
    """Pick per band the set nearest in T (highest P among ties); bands = distinct (numin,numax) ranges."""
    bands = {}
    for (t, p, nu, s) in sets:
        key = (round(nu[0], 1), round(nu[-1], 1))
        bands.setdefault(key, []).append((t, p, nu, s))
    out = np.zeros_like(nug)
    used = []
    for key, lst in bands.items():
        Tc = np.clip(T, min(x[0] for x in lst), max(x[0] for x in lst))
        dT = min(abs(x[0] - Tc) for x in lst)
        cand = [x for x in lst if abs(abs(x[0] - Tc) - dT) < 1e-6]
        t, p, nu, s = max(cand, key=lambda x: x[1])
        m = (nug >= nu[0]) & (nug <= nu[-1])
        v = np.interp(nug[m], nu, np.clip(s, 0, None))
        out[m] = np.maximum(out[m], v)  # overlapping band files: keep max (they are the same band at other T/P)
        used.append((key, t, p))
    return out, used


def build(species_extra=()):
    import h5py
    nug = nu_grid()
    h = h5py.File(PDB + 'Opacity_database_v1.3.hdf5', 'r')
    allsp = [k for k in h.keys() if not re.fullmatch(r'[A-Z][a-z]?\+?', k)]  # molecules only
    sp = list(dict.fromkeys(['NO2'] + KNOWN + allsp + list(species_extra)))
    sig = {}
    for k in sp:
        g = h[k]
        nu = g['nu'][:]
        ip = int(np.argmin(abs(g['log(P)'][:] - (-2.0))))
        lo, hi = np.searchsorted(nu, NU_MIN - 1), np.searchsorted(nu, NU_MAX + 1)
        idx = np.clip(np.searchsorted(nu[lo:hi], nug), 0, hi - lo - 1)
        ls = g['log(sigma)'][ip, :, lo:hi]  # (T, nu) log10 sigma in m^2 (SI); checked by test_forward_model_matches_poseidon
        arr = ls[:, idx].astype(np.float32)
        assert len(g['T'][:]) == len(TGRID) and np.allclose(g['T'][:], TGRID), k
        sig['P_' + k] = arr
        print('read', k, arr.shape, float(np.nanmax(arr)), flush=True)
    c = h5py.File(PDB + 'Opacity_database_cia.hdf5', 'r')
    for pair in ['H2-H2', 'H2-He', 'N2-N2']:
        g = c[pair]
        ln = np.interp(nug, g['nu'][:], np.arange(len(g['nu'][:])), left=-1, right=-1)
        L = g['log(cia)'][:]
        ii = np.clip(np.round(ln).astype(int), 0, L.shape[1] - 1)
        arr = L[:, ii].astype(np.float32)
        arr[:, ln < 0] = -99
        sig['CIA_' + pair] = arr; sig['CIAT_' + pair] = g['T'][:]
    np.savez(CACHE, nu=nug, **sig)
    print('saved', CACHE)


if __name__ == '__main__':
    build()
