# FREEZE amendments

## A1 (2026-12-13 08:40 local; pre-outcome for every survey gas: no target-gas statistic computed on any spectrum. Seen: the C5 code check and the C1/C2/C3 control runs only)
Implementation details the FREEZE left open or got slightly wrong. None changes the hypothesis, data, statistic or threshold rule.
1. Null Monte Carlo uses 1,000,000 realisations per test (FREEZE: 20,000), drawn exactly as z ~ N(0, G) with
   G = U U^T (the scan statistic depends on the data only through U r(y), so this equals simulating spectra). The
   exponential tail is fitted to the top 1000 (p0 = 1e-3) and gives the threshold c* = t0 + beta ln(p0 / (alpha/N)).
2. Fake molecules: s in {+-0.04, ..., +-0.30} in steps of 0.02 is 28 values, not the 26 written in the FREEZE.
3. "Coverage": a (spectrum, gas) test counts when the template at X = 0.1 is above 1e-9 (0.001 ppm) in >= 2 bins.
4. Stepwise BIC uses the archive errors; the inflation factor is computed after selection, as frozen.
5. Injection-recovery keeps the baseline design chosen on the real data (no re-selection per trial) and draws the
   noise analytically from G (identical to adding Gaussian noise to the baseline fit plus injected template).
6. Null tables are computed for every variant (needed for criterion (b)), not only the primary.
7. Controls were evaluated with a provisional N = 1800; they are re-evaluated with the survey N once known.
8. Observation (no change): the per-segment cubic baseline absorbs broad bands (> ~0.5 um). C2 shows it: H2O passes
   in PRISM/SOSS but not inside the 3-5 um G395 segments; CH4 in K2-18 b G395H (TS 0.3) and SO2 in WASP-39 b MIRI
   (TS 5-8) stay below threshold. The target bands are narrower (CF4 7.8 um, SF6 10.5 um, NO2 6.2 um, CFC/NF3
   9-12 um), but for broad bands the test is conservative and the limits in REPORT say so.

## A2 (2026-12-13 08:55 local; bug fix after a partial survey look)
What had been seen: a test run of the pass-2 code on the first 34 of 352 survey spectra (to debug stats.py), which
printed per-gas best limits. It showed NF3 "limits" from NIRSpec 3-5 um spectra, where NF3 has no fundamental band.
Cause, two bugs in reading the Totterdill et al. 2016 NF3 supplement:
1. The file holds two spectra, NF3 then CFC-115; the reader merged them, so CFC-115's 1100-1250 cm-1 bands were
   counted as NF3.
2. The measured cross-sections carry noise (negative values); clipping at zero left a positive noise floor that acted
   as continuum opacity everywhere in 580-2000 cm-1.
Fix: read NF3 only; zero values below 3x the noise RMS measured in 1600-1750 cm-1 (no NF3 band there). Weak real
combination bands near 1750-2000 cm-1 stay. Regression test test_nf3_reader_excludes_cfc115_and_noise added.
The 34 partial results were discarded (moved to the Trash) and the whole survey rerun with the fixed reader, so every
gas uses the same code. No other gas, threshold or rule changed. The partial look also showed one primary test
passing the (then much smaller, N = 56) threshold; that number is meaningless at the full N and is not used.

## A3 (2026-12-13 12:10 local; compute only, during the survey run)
The machine was CPU-starved (load 150-240 on 18 cores) and the shared 36 GiB memory guard was killing the largest
process of any lane every few seconds, so the survey ran far slower than planned. Changes:
1. Runner: the multiprocessing pool (which hangs when a worker is killed) was replaced by independent shard processes
   under a restart loop, checkpointing per (spectrum, variant) (src/shard.py, src/supervise.sh).
2. Speedups with identical results (checked on finished spectra: same TS, X95, G, fake-molecule TS and null t0;
   test_linear_tau_shortcut_matches_full_model added): transmission optical depth computed once per gas as
   tau0 + X tau1; binning uses the known monotonic order instead of a sort; parsed HITRAN files cached.
3. The null Monte Carlo for NON-primary variants uses 200,000 realisations (p0 = 1000/200,000 for the tail fit)
   instead of 1,000,000. Those nulls are used only for criterion (b) (does a candidate stay above threshold in every
   variant). The primary-variant nulls, which set every detection threshold, keep 1,000,000.
What had been seen: progress counts and timing only; the A2 partial look is the only earlier outcome view.

## A4 (2026-12-14 06:59 local; robustness, no outcome seen since the park)
The optional H2 variant for TOI-561 b (eclipse, 2319 K, 2.0 M_earth) has a diverging hydrostatic radius: an H2
envelope there is unbound. It crashed a shard deterministically, and the restart loop kept retrying it, which is why
33 spectra were unfinished at the park. Such a variant is now recorded as "unbound, not tested" (covered = False,
unbound = True) for every gas; the shard records any other exception and moves on instead of retrying. Remaining
spectra are now split over shards by their position in the unfinished list. Test
test_unbound_h2_variant_is_recorded_not_crashing added. No change to any finished result.

## A5 (2026-12-14 07:14 local; POST-OUTCOME, after the full survey result and blind referee round 1)
Referee R1 (MAJOR 2) noted that C3 draws its noise from the same Gaussian model that sets the threshold, so it is a
self-consistency check, and that no positive control covers the MIRI band behind the headline limits (the SO2 MIRI
control in C2 is not recovered). Added check, not part of the frozen plan: src/inject_real.py adds each gas template
to the real spectrum (not to the baseline fit) for every primary MIRI test that has an X_det (138 tests), at X_det,
X_det + 0.5 dex and X_det + 1 dex, and reruns the whole primary pipeline (stepwise baseline re-selected, errors
re-inflated, scan; null re-simulated with 20,000 draws only for bookkeeping). A test counts as recovered when TS
reaches its frozen c*. Outcome reported whatever it is; it changes no frozen number.
Also from R1, wording only: the controls are described as C1 and C5 pass/fail, C3 a self-consistency check, C2 and
C4 limitations; rocky-planet limits with no X_det are flagged as coming from tests with no power at threshold.
A5 continued (07:21): the detection check came back (5 of 138 MIRI injections at X_det recovered; 0 of 43
eclipse tests even at X_det + 1 dex) because the re-selected baseline absorbs much of an injected band. That puts the X95
limits in question too, so a coverage check was added before looking at any of its output: inject at each primary
test's X95 and X95 + 0.5 dex (every instrument; X95 <= -1.5) and rerun; the limit "covers" the injection when the new
X95 is at or above the injected X. (src/inject_real.py coverage)
