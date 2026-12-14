"""Permanent regression tests. Run: .venv/bin/python -m pytest -q tests"""
import os, sys, json, glob
import numpy as np
H = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(H, 'src'))
import fm, detect, ingest, opac, stats


def test_xsc_band_strengths():
    # integrated band strengths (cm/molecule) of the HITRAN 2012 sets near 296 K: known order 1e-17..1e-16
    for g, f in opac.XSC.items():
        sets = opac.read_xsc(os.path.join(H, 'data', 'xsec', f))
        assert len(sets) > 0
        warm = [s for s in sets if abs(s[0] - 296) < 10] or sets
        S = sum(np.trapezoid(np.clip(s, 0, None), nu) for (t, p, nu, s) in warm[:1])
        assert 1e-18 < S < 1e-15, (g, S)


def test_nf3_band():
    nu, s = opac.read_nf3(os.path.join(H, 'data', 'xsec', 'nf3', 'nf3.txt'))[0][2:]
    m = (nu > 850) & (nu < 1000)  # strong nu3 band near 905 cm-1 (11 um)
    assert np.trapezoid(np.clip(s[m], 0, None), nu[m]) > 1e-17


def test_forward_model_matches_poseidon():
    import subprocess, sys
    subprocess.run([sys.executable, os.path.join(H, 'tests', 'c5', 'compare.py')], check=True)  # own model vs stored POSEIDON run
    r = json.load(open(os.path.join(H, 'work', 'c5_result.json')))
    assert r['pass_15pct']
    for v in r['results'].values():
        assert abs(v['ratio'] - 1) < 0.15 and v['corr'] > 0.9


def test_template_zero_outside_band():
    p = dict(pl_name='t', pl_rade='2.6', pl_bmasse='8.6', pl_eqt='255', st_rad='0.44', st_teff='3457')
    pl = fm.Planet(p)
    wl = np.linspace(3.0, 5.0, 40); bw = np.full(40, 0.05)
    lm = fm.lam_mask_for(wl, bw, pad=0.0)
    fam = detect.Family(pl, 'H2', 1e4, False, lm)
    t = fam.delta('SF6', [1e-2])[0]  # SF6 band is at 10.5 um: nothing at 3-5 um
    assert np.all(np.abs(fm.bin_to(fam.lam, t, wl, bw)) == 0)


def test_template_monotone_in_X():
    p = dict(pl_name='t', pl_rade='2.6', pl_bmasse='8.6', pl_eqt='255', st_rad='0.44', st_teff='3457')
    pl = fm.Planet(p)
    wl = np.linspace(9.5, 11.5, 30); bw = np.full(30, 0.07)
    lm = fm.lam_mask_for(wl, bw, pad=0.0)
    fam = detect.Family(pl, 'H2', 1e4, False, lm)
    T = np.array([fm.bin_to(fam.lam, r, wl, bw) for r in fam.delta('SF6', [1e-8, 1e-6, 1e-4])])
    assert T[0].max() < T[1].max() < T[2].max() and T.min() >= -1e-12


def test_null_tail_matches_chi2_single_template():
    # one template: TS = max(0, 2 z - g) with z ~ N(0, g): P(TS > c) = P(Z > (c + g) / (2 sqrt g))
    from scipy.stats import norm
    g = 9.0
    detect.N_SIM = 200_000
    nt = detect.null_tail(np.array([[g]]), np.random.default_rng(1))
    c = nt['t0'] + nt['beta'] * np.log(nt['p0'] / 1e-4)
    p_true = norm.sf((c + g) / (2 * np.sqrt(g)))
    assert 0.3e-4 < p_true < 3e-4


def test_injection_rate_high_when_strong():
    G = np.diag(np.linspace(0.1, 200, len(detect.LOGX)))
    r = stats.inj_rates(G, 20.0, np.random.default_rng(2))
    assert r[float(detect.LOGX[-1])] > 0.99 and r[float(detect.LOGX[0])] < 0.05


def test_segments_split_gaps():
    wl = np.r_[np.linspace(3, 3.7, 30), np.linspace(4.0, 5.3, 40)]  # gap 0.3 > 5 x spacing (frozen rule)
    s = ingest.segments(wl)
    assert s.max() == 1 and (s == 0).sum() == 30


def test_legendre_caps_order():
    wl = np.r_[np.linspace(1, 2, 5), np.linspace(5, 6, 3)]
    seg = ingest.segments(wl)
    B = detect.legendre_design(wl, seg)
    assert B.shape[1] == 2 + 1  # 5 points -> order 1 (2 cols); 3 points -> offset only


def test_nf3_reader_excludes_cfc115_and_noise():
    # bug A2: the supplement's CFC-115 spectrum was merged into NF3, and clipped noise acted as continuum opacity
    nu, s = opac.read_nf3(os.path.join(H, 'data', 'xsec', 'nf3', 'nf3.txt'))[0][2:]
    assert nu.max() <= 2000.5 and np.all(np.diff(nu) > 0)
    assert np.all(s >= 0)
    q = (nu > 1600) & (nu < 1750)
    assert np.mean(s[q] > 0) < 0.02
    # CFC-115's strong 1100-1250 cm-1 bands must be absent: NF3 there is weak
    assert np.trapezoid(s[(nu > 1150) & (nu < 1250)], nu[(nu > 1150) & (nu < 1250)]) < 0.2 * np.trapezoid(s[(nu > 850) & (nu < 960)], nu[(nu > 850) & (nu < 960)])


def test_linear_tau_shortcut_matches_full_model():
    # A3 speedup: transmission templates via tau0 + X tau1 must equal the full forward model
    p = dict(pl_name='t', pl_rade='2.6', pl_bmasse='8.6', pl_eqt='255', st_rad='0.44', st_teff='3457')
    pl = fm.Planet(p)
    wl = np.linspace(9.5, 11.5, 30); bw = np.full(30, 0.07)
    lm = fm.lam_mask_for(wl, bw, pad=0.0)
    fam = detect.Family(pl, 'H2', 1e4, False, lm)
    fast = fam.delta('SF6', [1e-6])[0]
    full = fm.native_spectrum(pl, 'H2', 1e4, {'SF6': 1e-6}, lm) - fm.native_spectrum(pl, 'H2', 1e4, {}, lm)
    assert np.allclose(fast, full, rtol=1e-6, atol=1e-12)


def test_unbound_h2_variant_is_recorded_not_crashing():
    # bug (12-14): H2 variant for TOI-561 b (2300 K, 2 M_earth) has a diverging hydrostatic radius; it crashed a shard
    import pickle
    S = {s['sid']: s for s in pickle.load(open(os.path.join(H, 'work', 'spectra.pkl'), 'rb'))}
    o = detect.run_spectrum(S['S241'], gases=['NO2'], variant_names=['H2_P0.1'], nsim=20000)
    t = o['tests'][0]
    assert t.get('unbound') and not t['covered']
