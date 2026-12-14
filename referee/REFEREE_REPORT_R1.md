# Blind referee report: frozen JWST industrial-gas survey

Scope. I read FREEZE.md, FREEZE_AMENDMENTS.md, REPORT.md, README, LAUNCH_FACTS, src/, tests/, results/, indep/, and the per-test pickles in work/res and work/controls.
I recomputed from work/res/*.pkl: N = 649, the thresholds, the pass counts, the C4 fake-molecule breakdown, and the opacity magnitudes in work/opac.npz and work/xsc_*.npz.
I ran pytest: 11 of 12 passed. The 12th, test_xsc_band_strengths, needs the raw xsc files, which are absent, so I deselected it.
I could not check the raw HITRAN, NF3 and POSEIDON files, so I could not rebuild the opacities. I did not rerun the survey.
Several checks are therefore limited to internal consistency. The forward model against POSEIDON (C5) is taken from work/c5_result.json.

## Findings

### MAJOR
1. **Wording: the controls are not all passed, and C3 is not an independent test.**
   - REPORT.md:12 and README say "The controls pass" and "The method finds what it should".
   - C2 fails to recover known absorbers: SO2 in WASP-39 b MIRI LRS (TS 5-8 vs c* ~17), H2O inside G395 segments, CH4 in K2-18 b (REPORT.md:60-ish, A1 item 8).
   - C4 shows structure the null does not model (33 observed vs 0.28 expected, about 120x).
   - C3 (src/stats.py:35-43, 66-67) draws noise from the same Gaussian G that sets the threshold, and injects into the baseline best fit. The result "at least 94% recovered at 2x threshold" is therefore close to a restatement of the definition (noise-free Δχ² ≥ 2c*). It does not test the pipeline against real noise. "Injected signals are recovered" implies an end-to-end test that was not done.
   - Fix: say that only C1 and C5 are pass/fail validations. Describe C3 as a self-consistency check of the Monte Carlo. List C2 and C4 as partial failures or limitations.

2. **There is no positive control in the band that produces every headline limit, and the one MIRI attempt fails.**
   - The headline limits come from MIRI LRS at 5-12 µm: CF4 at 7.8 µm, SF6 at 10.5 µm, CFC and NF3 at 9-12 µm.
   - C1 is the CO2 4.3 µm band in NIRSpec, which is strong and narrow, in the regime where the method is strongest.
   - The only MIRI positive control, SO2 in WASP-39 b, is not recovered. No injection into real MIRI data exists, only analytic white-noise injection.
   - So the MIRI limits (REPORT.md:17-19, Table 1) and the X_det values are validated only by arithmetic. The report should state that no MIRI-band recovery was demonstrated.
   - An injection of the template into the real MIRI residuals, with recovery counted against the thresholds, would settle it. It is cheap and was not done.

3. **The C4 description is inaccurate, and C4 undermines the white-noise null in the very spectra behind the headline.**
   - REPORT.md C4 row (and README, LAUNCH_FACTS) say the excess is "in large NIRSpec G395 spectra where stretched templates land on CO2, H2O and SO2 structure".
   - My breakdown by instrument:
     - NIRSpec G395H: 14.
     - NIRSpec other: 6.
     - NIRSpec PRISM: 5.
     - NIRISS: 4.
     - NIRCam: 2.
     - MIRI LRS transmission: 2. These are WASP-107 b S061 and S062, the headline-limit planet.
   - There are 25 spectrum-gas tests with at least one fake above c*.
   - The "NIRSpec G395" explanation is unsupported, because only 14 of the 33 are G395H.
   - The most significant real test, WASP-17 b NIRISS NO2 (S138, TS 8.47), has 4 of its 28 fakes above c*. Its own p_shift is 0.18, because 5 of 28 fakes have TS ≥ 8.47. Its nominal local p of 0.0017 (REPORT.md Table 3) is therefore not an empirical p. The white-noise p is anti-conservative there by about 100x.
   - Correlated noise also makes X95 and X_det optimistic in the affected spectra. REPORT.md §5.3 limits this to "large NIRSpec", which is not what the data show.

4. **Rocky-planet limits come from tests whose maximum possible sensitivity is below the detection threshold.**
   - For GJ 486 b CFC-12 (S085, 22 points), the leverage dg saturates at 9.2-9.4 for X ≥ 1e-5.
   - For LHS 3844 b CFC-12 (S319), it saturates at 11. Both are below c* ≈ 17-18, so X_det is "none".
   - The "629x" and "1,990x Earth" X95 values (REPORT.md:21-23, README, LAUNCH_FACTS) are a Δχ² = 2.71 crossing on a profile whose total depth is about 9-11.
   - This is a roughly 1.7σ-class, noise-realisation-dependent statement. It is not a limit the data could have turned into a detection. It is formally correct as a one-sided 95% profile bound, but it is fragile, and the other CFC-12 rocky limit (L 168-9 b, log X -1.0 = 2e8x Earth) shows how weak the class is.
   - Fix: disclose that these limits sit where the test has no power at threshold. Flag them in Table 2. The headline should say so, not just "thousands of times Earth".

5. **Amendment honesty: the pre-outcome claims rest on self-reported timestamps, and A2 is outcome-informed.**
   - The git log (GIT_HISTORY_WORKING_REPO.txt) has the freeze at 08:31, then "Code, C5, controls C1-C3, amendment A1" at 08:41.
   - It then has "fix amendment timestamps" at 08:55:48, and "A4 timestamp fix" in e72e92a. A4 is stamped 06:59 but its commit is 06:57:50.
   - Amendment times were therefore edited after the fact. The README concedes the log "shows order, not proof".
   - A2 was triggered by looking at 34 survey results, including NF3 "limits" and one test that passed the then-tiny threshold. The test is not named. It changed the NF3 opacity: the 3×RMS noise cut and the CFC-115 removal.
   - The bug is real, the fix is physically motivated, the whole survey was rerun, and the disclosure is there. But the NF3 construction (zeroing σ below 3×RMS, REPORT item 8) is outcome-informed, and the NF3 limits should carry that label.
   - A1 changed the null N, the tail fit and the coverage rule after controls were run. Seen at that point were the C5/C1/C2/C3 results, not survey-gas statistics. This is plausible and consistent with A1's text, but unverifiable beyond the log.
   - The word "frozen before any gas statistic was computed" (REPORT.md header, FREEZE header) is true only in the sense of "before any target-gas statistic on survey spectra, apart from the A2 partial look". It should say so.

### MINOR (several are wording)
6. **"Most significant test" and p-values.**
   - p_local is NaN for every test with TS below the stored 2000th-largest null value, so "most significant" is ranked by TS and only one test has a resolved p.
   - REPORT.md §4 discloses this. The label "most significant" should add that the empirical p_shift is 0.18.

7. **The look-elsewhere correction is sound but its extrapolation is under-tested.**
   - Bonferroni over 649 primary (spectrum, gas) tests with Gaussian null draws through the identical scan is correct. It is conservative because variants are not counted and correlated reductions count as independent.
   - The exponential tail is fitted at p0 = 1e-3 and extrapolated about 65x to α/N = 1.5e-5. For Gaussian-type tails, which are concave in log p, this errs on the conservative side (a higher c*). I checked the direction analytically, not by simulation.
   - tests/test_pipeline.py:52-60 tolerates a factor of 3 in p, at only a 10x extrapolation. Tighten it to α/N.
   - The MC "null" ignores the selection effects of the data-driven stepwise baseline and of the error inflation.
   - c* values of 16-18 match a one-sided χ²₁ tail at 1.5e-5 (≈17.6), as expected.

8. **p_shift = 0 against 28 fakes is a weak criterion.**
   - It has resolution 1/28. Criterion (a) would be passed by chance about 3.6% of the time among exchangeable fakes.
   - It matters only if some test passes the threshold, and none did. The wording "binding" for criterion (a) is fine.
   - Tests S137 (WASP-17 b MIRI LRS NF3, TS 6.0) and S028 (WASP-107 b SF6, TS 4.8) have p_shift = 0 but TS far below c*. A reader might mistake them for near-misses.

9. **Limit assumptions are disclosed, but several are understated in the headline.**
   - The best-of-k selection (REPORT.md §5.6) applies to "13 spectra" for NO2 on WASP-107 b. So "95%" is not the coverage.
   - The cross-sections were measured at 180-296 K. WASP-107 b is at 736 K, and the clamped data at 296 K are used. At high T the bands broaden and peaks drop. This is flagged for CFCs on hot giants (§5.4) but not for the headline WASP-107 b numbers, which are the table's best.
   - A uniform VMR above a gray deck at 0.1 bar, isothermal at T_eq, is the model. The deck shifts the limits by 2 dex (REPORT.md §4). The README headline says "Best 95% upper limits ... log10 mixing ratio" without the deck caveat in the same sentence.
   - The H2 rocky variant is called "optimistic" (good).
   - X_det is a 50%-power value on a 0.5 dex grid against a threshold with Bonferroni α = 0.01. Say that in the table caption.

10. **The NF3 bands near 1750-2000 cm⁻¹ drive the NF3 limits from NIRSpec.** Examples are LHS 475 b at -6.0 and Table 2. These depend on the outcome-informed noise cut (finding 5) and a noisy lab spectrum. Item 8 of §5 flags this; keep it in the table, not only in the prose.

11. **Units and opacity checks (my recomputation).**
    - HITRAN cm² to m² (×1e-4, fm.py:40) is correct.
    - The band-integrated strengths I measured (CF4 1.9e-16, SF6 1.9e-16, CFC-12 7.7e-17 cm per molecule) match literature magnitude.
    - POSEIDON log σ is used as m². NO2 integrates to 5e-17 cm over 1550-1700 cm⁻¹, which is plausible. C5 agrees with POSEIDON 1.4 for CO2, H2O and SO2 (ratios 1.000, 1.055, 0.977) with the same database. That checks the transit geometry, not the HITRAN xsc path or NO2 specifically.
    - test_xsc_band_strengths (1e-18 < S < 1e-15) is too loose to catch a unit error of 1e4. Tighten it to within about 30% of the literature values.
    - src/opac.py:100 still carries a comment "log10 sigma [m^2]? -> checked below" that was never resolved in code.
    - Opacity sampling is point sampling at R = 10,000 of the POSEIDON grid. That is unbiased after binning but not documented.

12. **The eclipse model does not capture the physics of the planets in it.**
    - It uses a fixed T(P) with exponent 0.19, a gray-body deck at T_s and a blackbody star. Inversions are untested (disclosed, item 9).
    - Eclipse spectra give limits in Table 1 for HD 189733 b and WASP-69 b, and the rocky MIRI eclipses give the "629x" numbers. The sign convention and the deck-as-surface emission are plausible but unvalidated against a reference. C5 covers transmission only (the freeze describes C5 as a CO2/H2 on WASP-39 b transit check).

13. **README reproducibility and counts.**
    - The README says "An AI referee checked it in a clean room" and "an independent reimplementation reproduces the checked tests". The indep/ check shares fm.py, so it does not independently check the forward model, opacities or physics. It covers 7 tests. Say so.
    - The counts (352, 323, 75, 649 and per-gas 323/144/47/47/47/41) match the CSV and the pickles.
    - The pass count is 0 in the primary variant and in all variants (I recomputed 0 of 649 primary and 0 of 1939 secondary).

14. **"First" wording.** PRIOR_ART.md and REPORT.md §6 correctly hedge ("we did not find"). LAUNCH_FACTS bans "first search" unqualified. No instance of "detected", "ruled out" or "first" overclaims in REPORT.md or README. The phrase "excludes" is used for limits, with the model qualifiers. Good.

### Not found
- No FATAL issue. No sign, unit or threshold error that would flip the result "no test passes". The null, the Bonferroni count and the scan statistic are internally consistent (the pickled nulls give 0 passes at N = 649).
- The limits are formally correct under the stated model. The issues above are about what the controls establish and how the limits are worded.

VERDICT: REVISE
