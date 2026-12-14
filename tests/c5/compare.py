"""C5 comparison: own forward model vs POSEIDON, binned to R=100; band amplitudes must agree within 15%."""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'src'))
import fm
H = os.path.join(os.path.dirname(__file__), '..', '..')
ref = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'c5_poseidon.npz'))  # from poseidon_ref.py
p = dict(pl_name='W39', pl_rade=str(1.27 * 11.209), pl_bmasse=str(0.28 * 317.83), pl_eqt='1100', st_rad='0.939', st_teff='5400')
pl = fm.Planet(p)
wlb = np.exp(np.arange(np.log(2.6), np.log(11.8), 1 / 100.)); bw = wlb / 100
m = fm.lam_mask_for(wlb, bw, pad=0.02); lam = 1e4 / fm.nu()[m]
out = {}
bands = {'CO2': (4.15, 4.45), 'H2O': (2.6, 3.1), 'SO2': (7.0, 7.9)}
for sp, lx in [('CO2', -4.0), ('H2O', -3.0), ('SO2', -5.0)]:
    mine = fm.bin_to(lam, fm.native_spectrum(pl, 'H2', 1e4, {sp: 10 ** lx}, m) - fm.native_spectrum(pl, 'H2', 1e4, {}, m), wlb, bw)
    pos = fm.bin_to(ref['wl'], ref[f'{sp}_{lx}'] - ref[f'{sp}_-30.0'], wlb, bw)
    b = (wlb > bands[sp][0]) & (wlb < bands[sp][1])
    a1, a2 = mine[b].max(), pos[b].max()
    r = float(np.corrcoef(mine, pos)[0, 1])
    out[sp] = dict(own_peak_ppm=a1 * 1e6, poseidon_peak_ppm=a2 * 1e6, ratio=a1 / a2, corr=r)
    print(sp, out[sp])
ok = all(abs(v['ratio'] - 1) <= 0.15 for v in out.values())
os.makedirs(os.path.join(H, 'work'), exist_ok=True)
json.dump(dict(results=out, pass_15pct=ok), open(os.path.join(H, 'work', 'c5_result.json'), 'w'), indent=1)
print('C5 PASS' if ok else 'C5 FAIL')
