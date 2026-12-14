# Industrial-gas technosignatures in public JWST exoplanet spectra: a frozen survey and per-planet limits

Survey run 2026-12-13/14. Not peer-reviewed. Method frozen in [FREEZE.md](FREEZE.md) before any target-gas statistic
was computed on a survey spectrum, apart from the partial look described in amendment A2. Five amendments in
[FREEZE_AMENDMENTS.md](FREEZE_AMENDMENTS.md): A1-A4 (each timed, with what had been seen) and A5, a post-outcome
real-data injection check asked for by the blind referee. The amendment times are written by us; the git log shows
their order, not proof of what was seen when.

## Result in short
- Data: all 352 JWST transmission (276) and eclipse (76) spectra in the NASA Exoplanet Archive Atmospheric
  Spectroscopy table on 2026-12-13. 323 spectra of 75 planets have band coverage for at least one gas; the other 29
  are photometry or spectra with fewer than 5 points (26) or a planet with no archive parameters (TOI-836 c, 3).
- Gases: NO2, CFC-11, CFC-12, CF4, NF3, SF6. 649 covered (spectrum, gas) tests in the primary model
  (NO2 323, NF3 144, CFC-11 47, CFC-12 47, SF6 47, CF4 41).
- **No test passes the look-elsewhere threshold (family-wise alpha = 0.01, Bonferroni over the 649 tests), in the
  primary model or in any variant. There are no candidates.** The most significant test is NO2 in a WASP-17 b NIRISS
  spectrum: white-noise local p = 0.0017, about 1.1 after multiplying by the 649 tests. Its own fake-molecule p is 0.18
(5 of 28 wavelength-stretched templates do as well), so it is not a near miss.
- Pass/fail controls: CO2 in WASP-39 b is recovered above the same threshold in 7 of the 8 NIRSpec spectra that cover
  4.2-4.4 um (C1), and the forward model matches POSEIDON (C5). The weaker known bands are not all recovered (C2:
  SO2 in MIRI, H2O inside single G395 segments), and wavelength-shifted fake molecules cross the threshold 33 times
  against 0.28 expected (C4), so the white-noise null misses real structure in some spectra.
- Real-data injections (A5, post-outcome): a gas injected at a test's X95 is not hidden by the re-selected baseline
  in 451 of 458 tests (395 of them give a rerun limit at or above the injection, 56 give no limit at all); at X95 +
  0.5 dex, 438 of 458 (374 and 64); the 27 misses are 0.25-0.75 dex. This does not establish frequentist 95% coverage:
  the limits are nominal and conditional on the stepwise baseline not absorbing a real band. But the frozen
  analytic "detectable abundance" X_det is far too optimistic: only 5 of 138 MIRI injections at X_det were detected
  (17 at + 0.5 dex, 34 of 135 at + 1 dex, none of 43 in eclipse), because the re-selected baseline absorbs much of an
  injected band. These are upper limits, not demonstrated detection sensitivities.
- Best 95% upper limits (H2/He envelopes, isothermal, cloud deck at 0.1 bar): all from WASP-107 b MIRI LRS transits,
  log10 volume mixing ratio NO2 < -9.25, CFC-11 < -9.25, CFC-12 < -9.5, CF4 < -10.5, NF3 < -9.25, SF6 < -9.25. Each is
  the best of WASP-107 b's spectra with a limit (13 for NO2, 4-5 for the others), so its coverage is below the
  nominal 95%. WASP-107 b is at 736 K; the CFC, CF4 and SF6 cross-sections were measured at 296 K or below and are
  used unchanged, so these limits are formal numbers, not statements about a physically plausible atmosphere.
- Rocky planets (N2 atmosphere, deck 0.1 bar): the best limits are thousands of times Earth's 2019 levels or more,
  for example CFC-12 < 629 x Earth on GJ 486 b and < 1,990 x Earth on LHS 3844 b (both MIRI eclipse, so conditional on
  an atmosphere existing). These come from tests that could not reach the detection threshold at any abundance
  (X_det none): they are 95% bounds from a shallow likelihood profile, not detectable levels. No rocky limit reaches
  Earth level for any gas. SF6 has no rocky limit at all.

## 1. Data and provenance
Every spectrum's archive path, reference, bibcode, point counts, wavelength range, segment count and sha256 are in
[data/spectra/PROVENANCE.csv](data/spectra/PROVENANCE.csv); the archive .tbl files themselves are not redistributed
(the download list is `data/spectra/urls.txt`). Planet and star parameters: archive `pscomppars`, same day. All 75
tested planets have a measured mass, so the mass-radius fallback of FREEZE section 4 was never used. Only the archive table
was searched: MAST high-level science products and paper supplements that are not in the table are not included.

## 2. Method (summary; FREEZE.md is the full text)
- Opacities: HITRAN 2012 IR cross-sections (Harrison et al.) for CFC-11, CFC-12, CF4 and SF6; Totterdill et al. 2016
  (ACP 16, 11451) supplement for NF3; POSEIDON opacity database v1.3 (Zenodo 19595136) for NO2, the ten known gases
  used in baselines and controls, and CIA. HITRAN cross-sections are converted from cm^2 to m^2.
- Forward model (src/fm.py): isothermal transmission at the archive T_eq, 120 layers from 10 bar to 1e-8 bar,
  hydrostatic with g(r), path-length matrix; eclipse with a T(P) = T_s (P/P_c)^0.19 profile floored at T_s/2^0.25
  and a blackbody star. Opacity sampling at R = 10,000 over 0.5-13 um, averaged into each data bin.
  Check C5: CO2 band amplitude matches POSEIDON 1.4 to 0.0%, H2O to 5.5%, SO2 to 2.3% (limit 15%).
- Atmospheres: H2/He with a gray deck at 0.1 bar is primary for Rp >= 1.8 R_E; N2 with a deck (or surface) at
  0.1 bar is primary for Rp < 1.8 R_E. Variants: deck at 1 bar and 1 mbar; for H2 cases a masked background
  (H2O 1e-3, CH4 1e-5, CO2 1e-5); for small planets also an H2 envelope.
- Test per (spectrum, gas, variant): baseline = per-segment Legendre polynomials (order <= 3) plus known-gas
  templates chosen by stepwise BIC; errors inflated by sqrt(max(1, chi2_nu)); TS = the largest chi2 drop over a
  physical-abundance scan, log10 X from -12 to -1.
- Threshold: per-test null from 1,000,000 Gaussian draws through the same scan, exponential tail fitted to the top
  1000; c* is the TS at local p = 0.01/649. Typical c* is 17-18 where the template has real leverage.
- Candidate criteria (all required): above threshold; beats every one of 28 wavelength-stretched "fake molecule"
  templates in its own spectrum (p_shift = 0); above threshold in every variant; no other POSEIDON molecule explains
  half the TS; not contradicted by another spectrum of the planet.
- Limits: X95 = the smallest X above the best fit with Delta chi2 >= 2.71 (one-sided 95% profile likelihood).
  X_det = the smallest X (0.5 dex grid) that crosses the global threshold in >= 50% of 200 injections.

## 3. Controls
| control | rule | result |
|---|---|---|
| C1 positive: CO2 in WASP-39 b, CO2 removed from the baseline list | pass in >= 1 NIRSpec spectrum | **pass**: 7 of the 8 NIRSpec spectra covering 4.2-4.4 um (S003 TS 37.8 vs c* 16.9; S004 65.2; S008 27.0; S009 23.7; S010 83.1; S091 33.8; S122 46.4). S090 reaches 10.6, below its c* of 17.7. |
| C2 informative: H2O, SO2, CH4 | reported | H2O passes in WASP-39 b NIRISS SOSS (S005 TS 112.9, S082 33.0) and PRISM (S091 42.5, S122 57.3) but not inside single NIRSpec G395 segments. SO2 in WASP-39 b reaches TS 17.3 in S010 (c* 17.6) and 5-8 in MIRI LRS, below threshold. CH4: WASP-80 b NIRCam 5-9, K2-18 b NIRISS 13.0, K2-18 b G395H 0.3, all below threshold. |
| C3 injection (analytic) | >= 90% recovery at 2x threshold | met: minimum 0.94 over the 324 primary tests where an abundance at 2x threshold exists on the grid. The noise is drawn from the same Gaussian model that sets the threshold and the baseline is held fixed, so this checks the Monte Carlo's self-consistency, not the pipeline on real noise (see A5, section 4b). |
| C4 fake molecules | count vs alpha x tests | 33 of 18,172 fake-molecule tests exceed their threshold against 0.28 expected (NO2 18, NF3 14, SF6 1), in 25 spectrum-gas tests: NIRSpec G395H 14, other NIRSpec 6, NIRSpec PRISM 5, NIRISS 4 (all S138, WASP-17 b NO2), NIRCam 2, MIRI LRS 2 (S062 WASP-107 b NO2, S219 K2-22 b SF6). So the white-noise null misses structure across instruments, and as frozen the fake-molecule test (criterion a) is binding. No real test passed the threshold anyway. |
| C5 code check | band amplitude within 15% of POSEIDON | **pass** (above) |

Only C1 and C5 are pass/fail validations of the method. C1 is a strong, narrow NIRSpec band; no control
demonstrates recovery of a known band in MIRI, where the headline limits come from (the MIRI SO2 control in C2 is not
recovered). Section 4b adds post-outcome injections into the real spectra for that reason.

C2 shows the main weakness of the test: a per-segment cubic baseline absorbs bands broader than about 0.5 um. The
target bands are narrower (NO2 6.2 um, CF4 7.8 um, CFC and NF3 9-12 um, SF6 10.5 um), but where a band is broad the
test and its limits are conservative.

An independent reimplementation of the statistic from FREEZE.md alone ([indep/RESULTS.md](indep/RESULTS.md)). It
shares the forward model and opacities (src/fm.py), so it checks the statistic, not the physics; it covers 7 tests. It gives the same TS and X95 for the industrial-gas tests it checked (S043 SF6 TS 0,
X95 -9.25; S043 CFC-12 TS 0.017, X95 -8.75; S152 NO2 TS 0, X95 -6.75; S152 CF4 TS 1.34, X95 -2.75) and for the
controls (S003 CO2 37.76, S010 CO2 83.11, S043 SO2 5.08). Its c* differs only because it used a provisional N of 1800.

## 4. Survey outcome
- 0 of 649 primary tests pass. 0 tests pass in any variant. 0 candidates.
- Only one test has a local p small enough to be resolved by the stored null tail; every other test with TS > 0 has
  local p above about 2e-3.

### Table 1. Best limits, H2-envelope planets (primary variant H2, cloud deck 0.1 bar), top 8 per gas

† = in the real-data injection check (A5) a gas injected at X95 or X95 + 0.5 dex was not covered by the rerun limit (miss of 0.25-0.75 dex). X_det is the frozen analytic value (white noise, fixed baseline); real-data injections show it is optimistic (section 4b).

| gas | planet | Rp (R_E) | T (K) | log10 X95 | log10 X_det (analytic) | spectrum | n spectra with X95 |
|---|---|---|---|---|---|---|---|
| NO2 | WASP-107 b | 10.5 | 736 | -9.25 | -8.5 | S028 MIRI - LRS (transmission) | 13 |
| NO2 | HAT-P-12 b | 10.7 | 963 | -9.0 † | -7.5 | S337 MIRI (transmission) | 5 |
| NO2 | WASP-39 b | 14.3 | 1166 | -9.0 | -8.0 | S044 MIRI - LRS (transmission) | 16 |
| NO2 | GJ 1214 b | 2.7 | 567 | -8.75 | -7.5 | S019 MIRI - LRS (transmission) | 5 |
| NO2 | WASP-17 b | 21.0 | 1755 | -8.75 | -7.5 | S026 MIRI - LRS (transmission) | 8 |
| NO2 | HIP 67522 b | 10.0 | 1175 | -8.5 | -7.5 | S096 NIRSpec (transmission) | 3 |
| NO2 | WASP-94 A b | 17.7 | 1604 | -8.5 | -7.5 | S204 NIRSpec (transmission) | 5 |
| NO2 | HAT-P-26 b | 7.1 | 1080 | -8.25 | -7.0 | S222 NIRSpec - G395H (transmission) | 2 |
| CFC-11 | WASP-107 b | 10.5 | 736 | -9.25 | -8.5 | S062 MIRI - LRS (transmission) | 4 |
| CFC-11 | GJ 1214 b | 2.7 | 567 | -9.0 † | -7.5 | S019 MIRI - LRS (transmission) | 2 |
| CFC-11 | HAT-P-12 b | 10.7 | 963 | -8.75 | -7.5 | S337 MIRI (transmission) | 2 |
| CFC-11 | WASP-17 b | 21.0 | 1755 | -8.75 | -7.5 | S025 MIRI - LRS (transmission) | 4 |
| CFC-11 | HD 189733 b | 12.7 | 1209 | -8.0 | -7.5 | S127 MIRI - LRS (eclipse) | 2 |
| CFC-11 | WASP-39 b | 14.3 | 1166 | -8.0 | -7.5 | S043 MIRI - LRS (transmission) | 3 |
| CFC-11 | WASP-43 b | 10.4 | 1427 | -7.5 | -6.5 | S053 MIRI (transmission) | 9 |
| CFC-11 | WASP-69 b | 11.2 | 971 | -7.5 | -7.0 | S084 MIRI - LRS (eclipse) | 1 |
| CFC-12 | WASP-107 b | 10.5 | 736 | -9.5 | -9.0 | S028 MIRI - LRS (transmission) | 4 |
| CFC-12 | HAT-P-12 b | 10.7 | 963 | -9.0 | -8.0 | S337 MIRI (transmission) | 2 |
| CFC-12 | WASP-17 b | 21.0 | 1755 | -9.0 | -8.0 | S025 MIRI - LRS (transmission) | 4 |
| CFC-12 | GJ 1214 b | 2.7 | 567 | -8.75 | -8.0 | S019 MIRI - LRS (transmission) | 2 |
| CFC-12 | WASP-39 b | 14.3 | 1166 | -8.75 | -8.0 | S043 MIRI - LRS (transmission) | 3 |
| CFC-12 | HD 189733 b | 12.7 | 1209 | -8.0 | -7.5 | S127 MIRI - LRS (eclipse) | 2 |
| CFC-12 | WASP-43 b | 10.4 | 1427 | -8.0 † | -6.5 | S052 MIRI (transmission) | 9 |
| CFC-12 | LTT 3780 c | 2.4 | 359 | -7.75 | -4.5 | S281 MIRI (transmission) | 2 |
| CF4 | WASP-107 b | 10.5 | 736 | -10.5 | -9.5 | S062 MIRI - LRS (transmission) | 4 |
| CF4 | WASP-39 b | 14.3 | 1166 | -9.75 | -8.5 | S043 MIRI - LRS (transmission) | 3 |
| CF4 | HAT-P-12 b | 10.7 | 963 | -9.25 | -8.0 | S337 MIRI (transmission) | 2 |
| CF4 | WASP-17 b | 21.0 | 1755 | -9.25 | -8.0 | S025 MIRI - LRS (transmission) | 4 |
| CF4 | WASP-69 b | 11.2 | 971 | -9.25 † | -7.5 | S084 MIRI - LRS (eclipse) | 1 |
| CF4 | WASP-43 b | 10.4 | 1427 | -8.25 † | -7.0 | S048 MIRI (eclipse) | 9 |
| CF4 | GJ 1214 b | 2.7 | 567 | -7.5 | none | S000 MIRI - LRS (eclipse) | 1 |
| CF4 | GJ 436 b | 4.2 | 686 | -7.25 | none | S148 MIRI - LRS (eclipse) | 1 |
| NF3 | WASP-107 b | 10.5 | 736 | -9.25 | -8.5 | S028 MIRI - LRS (transmission) | 5 |
| NF3 | HAT-P-12 b | 10.7 | 963 | -8.25 | -7.0 | S337 MIRI (transmission) | 4 |
| NF3 | HIP 67522 b | 10.0 | 1175 | -8.25 † | -6.5 | S098 NIRSpec (transmission) | 3 |
| NF3 | Kepler-51 d | 9.7 | 381 | -8.0 | -7.0 | S296 NIRSpec - PRISM (transmission) | 1 |
| NF3 | HD 189733 b | 12.7 | 1209 | -7.75 | -7.0 | S127 MIRI - LRS (eclipse) | 2 |
| NF3 | WASP-17 b | 21.0 | 1755 | -7.75 | -6.5 | S026 MIRI - LRS (transmission) | 4 |
| NF3 | WASP-39 b | 14.3 | 1166 | -7.75 | -7.0 | S008 NIRSpec (transmission) | 10 |
| NF3 | GJ 1214 b | 2.7 | 567 | -7.5 | -7.0 | S019 MIRI - LRS (transmission) | 2 |
| SF6 | WASP-107 b | 10.5 | 736 | -9.25 | -9.0 | S062 MIRI - LRS (transmission) | 4 |
| SF6 | WASP-39 b | 14.3 | 1166 | -9.25 | -7.5 | S043 MIRI - LRS (transmission) | 3 |
| SF6 | GJ 1214 b | 2.7 | 567 | -8.5 | -7.5 | S019 MIRI - LRS (transmission) | 1 |
| SF6 | HAT-P-12 b | 10.7 | 963 | -8.25 | -7.5 | S337 MIRI (transmission) | 2 |
| SF6 | HD 189733 b | 12.7 | 1209 | -8.25 | -8.0 | S127 MIRI - LRS (eclipse) | 2 |
| SF6 | WASP-17 b | 21.0 | 1755 | -8.25 | -7.0 | S025 MIRI - LRS (transmission) | 2 |
| SF6 | WASP-69 b | 11.2 | 971 | -8.25 | none | S084 MIRI - LRS (eclipse) | 1 |
| SF6 | WASP-43 b | 10.4 | 1427 | -7.75 † | -1.5 | S053 MIRI (transmission) | 9 |

### Table 2. Rocky planets (Rp < 1.8 R_E, primary variant N2, deck 0.1 bar): every planet with an X95

X_det "none": no abundance up to 0.1 would cross the detection threshold in this test, so the limit is a 95% bound from a test with no power to detect at threshold. NF3 limits from NIRSpec rest on weak combination bands and on the A2 noise cut (outcome-informed). † as in Table 1.

| gas | planet | Rp (R_E) | T (K) | log10 X95 | X95 / Earth 2019 | log10 X_det (analytic) | spectrum |
|---|---|---|---|---|---|---|---|
| NO2 | LHS 3844 b | 1.29 | 816 | -5.25 | n/a | none | S319 MIRI - LRS (eclipse) |
| NO2 | TOI-1685 b | 1.42 | 1000 | -5.25 | n/a | none | S277 NIRSpec - G395H (transmission) |
| NO2 | GJ 1132 b | 1.19 | 584 | -5.0 | n/a | -3.0 | S264 NIRSpec (transmission) |
| NO2 | GJ 486 b | 1.29 | 696 | -5.0 | n/a | -1.5 | S007 NIRSpec (transmission) |
| NO2 | L 98-59 b | 0.84 | 620 | -4.75 | n/a | -1.0 | S144 NIRSpec (transmission) |
| NO2 | LHS 475 b | 0.99 | 586 | -4.75 | n/a | none | S024 NIRSpec - G395H (transmission) |
| NO2 | L 168-9 b | 1.63 | 998 | -3.75 | n/a | none | S133 NIRSpec (transmission) |
| NO2 | L 98-59 c | 1.33 | 526 | -3.75 | n/a | none | S154 NIRSpec (transmission) |
| NO2 | L 98-59 d | 1.63 | 416 | -3.0 | n/a | none | S103 NIRSpec (transmission) |
| NO2 | TRAPPIST-1 c | 1.10 | 340 | -3.0 | n/a | none | S201 NIRSpec - PRISM (transmission) |
| NO2 | TRAPPIST-1 b | 1.12 | 398 | -2.75 | n/a | -1.0 | S202 NIRSpec - PRISM (transmission) |
| NO2 | TRAPPIST-1 e | 0.92 | 250 | -2.75 | n/a | none | S217 NIRSpec - PRISM (transmission) |
| NO2 | LHS 1140 b | 1.73 | 226 | -2.5 | n/a | none | S079 NIRSpec (transmission) |
| NO2 | LTT 1445 A b | 1.34 | 431 | -1.0 | n/a | none | S182 MIRI (eclipse) |
| CFC-11 | GJ 486 b | 1.29 | 696 | -6.0 | 4,421 | none | S085 MIRI (eclipse) |
| CFC-11 | LHS 3844 b | 1.29 | 816 | -5.5 | 13,980 | none | S319 MIRI - LRS (eclipse) |
| CFC-11 | GJ 1132 b | 1.19 | 584 | -5.25 | 24,860 | none | S099 MIRI - LRS (eclipse) |
| CFC-12 | GJ 486 b | 1.29 | 696 | -6.5 | 629 | none | S085 MIRI (eclipse) |
| CFC-12 | LHS 3844 b | 1.29 | 816 | -6.0 | 1,988 | none | S319 MIRI - LRS (eclipse) |
| CFC-12 | L 168-9 b | 1.63 | 998 | -1.0 | 2.0e+08 | none | S135 MIRI - LRS (transmission) |
| CF4 | GJ 486 b | 1.29 | 696 | -4.75 | 2.1e+05 | none | S085 MIRI (eclipse) |
| NF3 | LHS 475 b | 0.99 | 586 | -6.0 † | 4.9e+05 | none | S020 NIRSpec - G395H (transmission) |
| NF3 | LHS 3844 b | 1.29 | 816 | -3.5 | 1.5e+08 | none | S319 MIRI - LRS (eclipse) |
| NF3 | GJ 486 b | 1.29 | 696 | -3.25 | 2.7e+08 | none | S085 MIRI (eclipse) |
| NF3 | L 98-59 b | 0.84 | 620 | -1.25 | 2.7e+10 | none | S144 NIRSpec (transmission) |
| SF6 | (none) | | | | | | |

### Table 3. Primary tests whose local p falls inside the stored null tail (every other test with TS > 0 has p above that tail, about 2e-3); the candidate threshold is p < 0.01/N_tests = 1.5e-5

| spectrum | planet | gas | TS | c* | p_local | p_local x N_tests | p_shift |
|---|---|---|---|---|---|---|---|
| S138 NIRISS | WASP-17 b | NO2 | 8.47 | 17.61 | 0.0017 | 1.11 | 0.18 |

### 4b. Real-data injections (amendment A5, post-outcome)
Asked for by the referee (round 1). The gas template is added to the real spectrum and the whole primary pipeline is
rerun: baseline re-selected, errors re-inflated, scan. Files: [results/injection_real_miri.csv](results/injection_real_miri.csv),
[results/injection_real_coverage.csv](results/injection_real_coverage.csv), code `src/inject_real.py`.

| check | injected at | result |
|---|---|---|
| detection, every primary MIRI test with an analytic X_det (138) | X_det | 5 of 138 pass the frozen threshold (transmission 5 of 95, eclipse 0 of 43) |
| | X_det + 0.5 dex | 17 of 138 (transmission 17 of 95, eclipse 0 of 43) |
| | X_det + 1 dex | 34 of 135 (transmission 34 of 92, eclipse 0 of 43) |
| injection not hidden, every primary test with X95 <= -1.5 (458) | X95 | rerun X95 at or above the injected X in 395; no rerun limit in 56; below it (miss) in 7 |
| | X95 + 0.5 dex | 374; no limit 64; miss 20. Misses are 0.25-0.75 dex (median 0.25); 11 of the 27 are WASP-43 b MIRI |

What this means. If the gas were present at a test's X95, the re-selected baseline would hide it (rerun limit below
the truth) in 7 of 458 tests, and in 20 of 458 at X95 + 0.5 dex. That shows the baseline does not usually make a
limit tighter than the truth; it does not show frequentist 95% coverage, which would need many noise realisations
with the full selection inside. The X95 values are nominal and conditional on the baseline not absorbing a real
band. The analytic X_det is clearly optimistic: when the band is really there, the stepwise
baseline picks known-gas columns at high abundance (CH4, HCN, NH3, CO2 or OCS at 1e-2 in MIRI) that soak up much of
it, which the fixed-baseline Gaussian calculation leaves out. So the X_det column is not the abundance this pipeline
would have detected, only an optimistic bound on it; the real detection threshold is more than 1 dex higher in most
MIRI transmission tests and was not reached at all in MIRI eclipse. For eclipse we did not isolate the cause:
baseline absorption is what the logs show (known-gas columns at 1e-2 are selected), but a mismatch between the
injected template and the one rebuilt from the injected spectrum (its brightness temperature is re-estimated) may
add to it. Each injection is one noise realisation (the
real data), so these are rates over tests, not per-test probabilities.

Full tables: [results/limits_by_planet.csv](results/limits_by_planet.csv) (every planet x gas x variant, with
Earth multiples for rocky planets) and [results/tests_all.csv](results/tests_all.csv) (every test). Figure:
[results/fig_limits.png](results/fig_limits.png).

![limits](results/fig_limits.png)

Earth 2019 references (IPCC AR6 WG1 Table 2.2): CFC-11 226.2 ppt, CFC-12 503.1 ppt, CF4 85.5 ppt, SF6 9.95 ppt,
NF3 2.05 ppt. NO2 has no well-mixed Earth value; with a 0.1-1 ppb column mean (log10 X about -10 to -9) the best
rocky NO2 limit (log10 X < -5.25) is roughly 5,000-50,000 times higher.

How the limits move with the model (median shift of the best log10 X95 per planet and gas, vs primary):
deck at 1 bar -0.25 dex (H2) and -1.0 dex (N2); deck at 1 mbar +2.0 dex (both); masked H2 background +1.0 dex
(range 0 to +3.0; CF4 on WASP-107 b goes from -10.5 to -8.25); an H2 envelope on a small planet -3.0 dex
(that is the optimistic case, not a limit on an N2 atmosphere).

## 5. What this is and what it is not (self-attack)
1. **Model-dependent limits.** Isothermal transmission, one fixed T(P) for eclipses, a gray deck, a uniform mixing
   ratio. The variants show the deck pressure alone moves the limits by about 2 dex. They are limits for the stated
   model, not model-independent exclusions.
2. **The baseline absorbs broad features.** See C2. That makes the test conservative, not liberal.
3. **Correlated noise** is not modelled beyond the chi2_nu inflation. C4 shows structure the white-noise null does
   not capture in NIRSpec, NIRISS, NIRCam and two MIRI tests; criterion (a) guards candidates against it. The
   white-noise local p of the most significant test (S138) is not an empirical p: its fake-molecule p is 0.18. The
   X95 profiles are not widened for correlated noise beyond the chi2_nu inflation, so "95%" is nominal.
3b. **Detection sensitivity is not demonstrated.** The real-data injections (4b) show the analytic X_det is optimistic
   by more than 1 dex for most MIRI tests, and MIRI eclipse tests did not detect injections even 1 dex above X_det.
   The stepwise known-gas baseline, which makes false positives from known gases unlikely, is also what absorbs a real
   band. Quote the X95 limits, not X_det, as what the data say.
4. **Cross-section temperatures.** The CFC, CF4 and SF6 data were measured at about 190-296 K and NF3 at 296 K; they
   are used unchanged at the nearest (clamped) temperature for planets up to about 2000 K, including WASP-107 b
   (736 K), source of every best limit. Hot bands broaden and peaks drop, which this ignores. CFCs would not survive at
   those temperatures, so for hot giants these limits are formal sensitivity numbers, not plausible-atmosphere ones.
5. **Rocky eclipse limits** (GJ 486 b, LHS 3844 b, GJ 1132 b MIRI) assume an N2 atmosphere with a 0.1 bar deck. Several of
   these planets show no evidence of a thick atmosphere; if there is none, the limits do not apply. Every rocky limit
   in Table 2 except a few NO2 ones comes from a test with no X_det: the whole template, at any abundance up to 0.1,
   is worth less Delta chi2 than the detection threshold, so the X95 sits on a shallow profile.
5b. **The eclipse model** (fixed T(P) exponent, deck emitting at T_s, blackbody star) is not checked against a
   reference code; C5 covers transmission only.
6. **Best-of-k per planet.** A planet's best X95 is the lowest over its spectra, so its coverage is below 95% when
   several spectra exist (`n_spectra_with_X95` in the table). X_det depends only on the noise and the threshold, not
   on the data values, so it is not affected.
7. **Several reductions of the same data** count as separate tests, which makes N, and so the threshold, conservative.
8. **NF3 from NIRSpec alone** (for example LHS 475 b) relies on weak combination bands at 1750-2000 cm^-1, close to
   the lab spectrum's noise level after the A2 cut. The cut itself was chosen after the A2 partial look, so the NF3
   cross-section is outcome-informed. Treat those NF3 limits as the weakest in the table.
9. **Only absorption** is tested in eclipse; an emission feature from a thermal inversion would be missed.
10. **Not tested:** the H2-envelope variant of TOI-561 b (unbound at 2319 K, amendment A4); TOI-836 c (no archive
    parameters); 26 photometric or short spectra; spectra outside the archive table.
11. **Amendments.** A2 fixed an NF3 reader bug after a partial look at 34 spectra and reran the whole survey; that look
    showed one test above a then-tiny threshold (N = 56), not used. A1, A3 and A4 change implementation and compute,
    not the hypothesis, threshold rule or candidate criteria. A5 is post-outcome and adds checks only.
12. **Monte Carlo details.** The exponential tail is fitted at p = 1e-3 and extrapolated to 1.5e-5. For Gaussian-type
    tails this errs toward a higher c* (conservative); the resulting c* of 16-18 match a one-sided chi2_1 tail at
    1.5e-5 (about 17.6). The null does not include the data-driven stepwise selection or the error inflation.
    Criterion (a) has a resolution of 1/28.

## 6. Prior work
See [PRIOR_ART.md](PRIOR_ART.md). The detectability of these gases with JWST has been modelled (for example
Lin et al. 2014 for CF4 and CFC-11; Haqq-Misra et al. 2022 for CFCs on TRAPPIST-1e; Schwieterman et al. 2024 for
fluorinated gases), and Lustig-Yaeger et al. 2023 retrieved NO2 and CFCs from Earth's own transmission spectrum.
We did not find a search of observed exoplanet spectra for these gases, or published upper limits on them. The
appendices of every JWST retrieval paper were not checked, so an incidental NO2 parameter in one of them is possible.

Fresh-clone check (2026-12-14, `src/rerun_check.py`): from a clean clone, the
parsed spectra and the opacity cache are bit-identical, the 12 tests pass, and rebuilding every table from the stored
per-test products reproduces `results/` byte for byte. Rerunning six spectra from scratch (S062, S138, S085, S319,
S043, S020; 104 covered tests over all variants) reproduces every TS, X95, baseline selection, fake-molecule TS and
template matrix. Only the Monte Carlo null tails differ, in spectra finished before amendment A3 (174 of 352): primary-variant t0
and beta agree to within 0.023, which moves c* by about 0.1 out of 17. We have not pinned down why (the draws are
seeded the same way, and TS and the template matrix agree exactly), so it is an open nondeterminism in the null
tails, small against the thresholds. The non-primary nulls of those spectra were drawn 1e6 times and a rerun draws 2e5 (A3), so they differ by Monte Carlo
noise (up to 3.1 in t0 or beta). Neither changes any outcome: the largest primary TS/c* is 0.55. The closest test in any variant is S138 (WASP-17 b
NIRISS) NO2 with the deck at 1 bar, TS 16.2 against c* 17.1, a variant whose null used 1e6 draws; a variant alone
cannot make a candidate, and the same spectrum's primary test is 8.5 against 17.6 with p_shift 0.18.

## 7. Reproduce
```
uv venv .venv && uv pip install -r requirements.txt
.venv/bin/python src/ingest.py           # downloads listed in data/spectra/urls.txt -> work/spectra.pkl
.venv/bin/python src/opac.py             # needs the HITRAN 2012 xsc files, the NF3 supplement and POSEIDON v1.3
src/supervise.sh 3                       # survey shards (hours on a busy 18-core machine)
.venv/bin/python src/stats.py survey && .venv/bin/python src/stats.py controls
.venv/bin/python src/candidates.py && .venv/bin/python src/report_tables.py
.venv/bin/python src/report_md.py && .venv/bin/python src/figure.py
python src/inject_real.py && python src/inject_real.py coverage   # A5 checks (SHARD=K/N to split)
.venv/bin/python -m pytest tests -q      # 12 tests
```
