"""Markdown tables for REPORT.md, generated from results/limits_by_planet.csv and results/tests_all.csv."""
import csv, os, json
H = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EARTH = {'CFC11': 226.2e-12, 'CFC12': 503.1e-12, 'CF4': 85.5e-12, 'SF6': 9.95e-12, 'NF3': 2.05e-12}
GASES = ['NO2', 'CFC11', 'CFC12', 'CF4', 'NF3', 'SF6']
NICE = {'NO2': 'NO2', 'CFC11': 'CFC-11', 'CFC12': 'CFC-12', 'CF4': 'CF4', 'NF3': 'NF3', 'SF6': 'SF6'}
L = list(csv.DictReader(open(os.path.join(H, 'results', 'limits_by_planet.csv'))))
T = list(csv.DictReader(open(os.path.join(H, 'results', 'tests_all.csv'))))
out = []
COV = {}  # (sid, gas) -> False if a real-data injection at X95 or X95 + 0.5 dex was not covered by the rerun limit (A5)
_cf = os.path.join(H, 'results', 'injection_real_coverage.csv')
if os.path.exists(_cf):
    for r in csv.DictReader(open(_cf)):
        COV[(r['sid'], r['gas'])] = COV.get((r['sid'], r['gas']), True) and r['covered'] == 'True'
def flag(r):
    return ' †' if COV.get((r['best_logX95_sid'], r['gas'])) is False else ''
def f(x): return '' if x == '' else x
def instr(s): return (s.replace(' (MIRI)', '').replace(' (NIRSpec)', '').replace(' (NIRISS)', '').replace(' (NIRCam)', '').replace('Near Infrared Spectrograph', 'NIRSpec').replace('Mid-Infrared Instrument', 'MIRI')
                      .replace('Near-Infrared Imager and Slitless Spectrograph', 'NIRISS').replace('Near Infrared Imager and Slitless Spectrograph', 'NIRISS').replace('Near Infrared Camera', 'NIRCam'))
out.append('### Table 1. Best limits, H2-envelope planets (primary variant H2, cloud deck 0.1 bar), top 8 per gas\n\n'
           '† = in the real-data injection check (A5) a gas injected at X95 or X95 + 0.5 dex was not covered by the rerun limit (miss of 0.25-0.75 dex). '
           'X_det is the frozen analytic value (white noise, fixed baseline); real-data injections show it is optimistic (section 4b).\n')
out.append('| gas | planet | Rp (R_E) | T (K) | log10 X95 | log10 X_det (analytic) | spectrum | n spectra with X95 |')
out.append('|---|---|---|---|---|---|---|---|')
for g in GASES:
    rows = [r for r in L if r['gas'] == g and r['primary'] == 'True' and r['variant'].startswith('H2') and r['best_logX95'] != '']
    rows.sort(key=lambda r: float(r['best_logX95']))
    for r in rows[:8]:
        out.append(f"| {NICE[g]} | {r['pl_name']} | {float(r['Rp_e']):.1f} | {float(r['T_K']):.0f} | {r['best_logX95']}{flag(r)} | {r['best_logXdet'] or 'none'} | {r['best_logX95_sid']} {instr(r['best_logX95_instr'])} ({r['best_logX95_kind']}) | {r['n_spectra_with_X95']} |")
out.append('\n### Table 2. Rocky planets (Rp < 1.8 R_E, primary variant N2, deck 0.1 bar): every planet with an X95\n\n'
           'X_det "none": no abundance up to 0.1 would cross the detection threshold in this test, so the limit is a 95% bound from a test with no power to detect at threshold. '
           'NF3 limits from NIRSpec rest on weak combination bands and on the A2 noise cut (outcome-informed). † as in Table 1.\n')
out.append('| gas | planet | Rp (R_E) | T (K) | log10 X95 | X95 / Earth 2019 | log10 X_det (analytic) | spectrum |')
out.append('|---|---|---|---|---|---|---|---|')
for g in GASES:
    rows = [r for r in L if r['gas'] == g and r['primary'] == 'True' and r['variant'].startswith('N2') and r['best_logX95'] != '']
    rows.sort(key=lambda r: float(r['best_logX95']))
    if not rows:
        out.append(f"| {NICE[g]} | (none) | | | | | | |")
    for r in rows:
        m = 10**float(r['best_logX95'])/EARTH[g] if g in EARTH else None
        em = 'n/a' if m is None else (f"{m:,.0f}" if m < 1e5 else f"{m:.1e}")
        out.append(f"| {NICE[g]} | {r['pl_name']} | {float(r['Rp_e']):.2f} | {float(r['T_K']):.0f} | {r['best_logX95']}{flag(r)} | {em} | {r['best_logXdet'] or 'none'} | {r['best_logX95_sid']} {instr(r['best_logX95_instr'])} ({r['best_logX95_kind']}) |")
out.append('\n### Table 3. Primary tests whose local p falls inside the stored null tail (every other test with TS > 0 has p above that tail, about 2e-3); the candidate threshold is p < 0.01/N_tests = 1.5e-5\n')
out.append('| spectrum | planet | gas | TS | c* | p_local | p_local x N_tests | p_shift |')
out.append('|---|---|---|---|---|---|---|---|')
N = json.load(open(os.path.join(H, 'results', 'summary.json')))['N_tests']
P = [r for r in T if r['primary'] == 'True' and r['p_local'] not in ('', 'nan') and float(r['p_local']) < 1]
P.sort(key=lambda r: float(r['p_local']))
for r in P:
    out.append(f"| {r['sid']} {instr(r['instrument'])} | {r['pl_name']} | {NICE[r['gas']]} | {float(r['TS']):.2f} | {float(r['cstar']):.2f} | {float(r['p_local']):.2g} | {float(r['p_local'])*N:.2f} | {float(r['p_shift']):.2f} |")
open(os.path.join(H, 'results', 'tables.md'), 'w').write('\n'.join(out) + '\n')
print('\n'.join(out))
