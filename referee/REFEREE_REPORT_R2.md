# Blind referee report, round 2: frozen JWST industrial-gas survey

Scope. I read FREEZE/AMENDMENTS/REPORT, the round-1 report and response, src/ (stats.py, inject_real.py, detect.py excerpts), tests, results/.
Recomputed from results/*.csv: 649 primary tests and 0 passes (tests_all.csv); A5 detection counts (5/138, 17/138, 34/135 at X_det + 0/0.5/1 dex; 43 eclipse tests, 0 passed);
A5 coverage counts (451/458 at X95, 438/458 at +0.5 dex). All match REPORT.md 4b.
Not checked: raw HITRAN/NF3/POSEIDON files, opacity rebuild, a full survey rerun, the eclipse model against a reference code. I did not re-execute inject_real.py (needs work/spectra.pkl run time).

## Round-1 MAJOR points
1. Controls wording: RESOLVED. REPORT.md:19-23 and the section 3 note say only C1 and C5 are pass/fail, C3 is self-consistency, C2/C4 are limitations.
2. No MIRI positive control: PARTLY RESOLVED. The real-data injection (A5) was run and honestly reports that the analytic X_det is optimistic. But the new coverage claim built on it is overstated (finding A).
3. C4 breakdown: RESOLVED (instrument breakdown given, S138 p_shift 0.18 next to its white-noise p).
4. Rocky limits without power: RESOLVED (Table 2 caption, headline text, section 5 item 5).
5. Amendment honesty: RESOLVED. Header and item 11 state the A2 partial look, that times are self-written, and that the NF3 cut is outcome-informed. A5 is labelled post-outcome. Remaining caveat is inherent: ordering is shown only by the git log.

## New findings

### MAJOR
A. **The A5 coverage check cannot test 95% coverage, and "limits hold" is overstated.** REPORT.md:22-24, 4b "What this means".
 - A gas injected at the old X95 into data whose best fit is near zero gives a rerun X_hat near the injection and a rerun X95 above it. The check passes almost by construction. It fails only when the re-selected baseline eats the band. It therefore shows the limit is not made *tighter* by absorption. It does not show frequentist coverage.
 - "Covered" counts a test with no rerun limit (logX95_new empty) as covered (inject_real.py:47, `x95n is None or ...`). In injection_real_coverage.csv that is 56 of 458 at X95 and 64 of 458 at +0.5 dex (12-14%). The text says "still inside the rerun limit", which is false for these. Report the split.
 - The misses (7, then 20 more at +0.5 dex, mostly WASP-43 b MIRI) are the cases where the baseline does absorb the band. Together with the 5/138 detection result this means the X95 values are conditional on the stepwise baseline not absorbing the real band. Say so in 5 and in the headline; at present the Table 1 limits, including every "best" limit, read as unconditional on that.
 - Fix: reword to "an injected gas at X95 is not hidden by the baseline in 451/458 tests (of which 56 have no rerun limit)", and drop the claim that the checks show the limits "behave as limits".

B. **The headline limits are best-of-k and use cross-sections 440+ K colder than the planet** (WASP-107 b, 736 K, 13 NO2 spectra; REPORT.md:30-32, section 5 items 4 and 6). Disclosed, but only in prose. Add the n_spectra column to the headline and a statement that the CFC/CF4/SF6 limits at 736 K are formal, not physical. The data are present; this is wording.

### MINOR
- C. C4 is still unexplained structurally: 33 vs 0.28 expected means the threshold (white-noise null) is anti-conservative in an unknown fraction of spectra, including two MIRI LRS ones. Criterion (a) is the only guard and has resolution 1/28 (disclosed, 5 item 12). X95 profile widths are also not inflated for correlated noise beyond chi2_nu; state that 95% is nominal.
- D. R1 point 7 (tolerance) is unchanged: tests/test_pipeline.py:52-57 accepts p within 3x at a 10x extrapolation, while the survey extrapolates ~65x. The REPORT.md item 12 argument (concave Gaussian tail => conservative c*) is plausible but not tested by simulation. The unexplained t0/beta differences between reruns (up to 0.023, "not pinned down", REPORT.md section 6) are small (c* ~0.1) but an unexplained nondeterminism; flag it in the results.
- E. The eclipse model is unvalidated (5b, disclosed). 43 of 43 eclipse injections undetected even at +1 dex suggests either an absorbing baseline or an injection/model mismatch; the report offers only the former. Mention that the cause was not isolated.
- F. test_xsc_band_strengths (1e-18 < S < 1e-15) cannot catch a 1e4 unit slip; unchanged by choice. C5 covers the POSEIDON path only. I could not verify the HITRAN cm^2->m^2 path (fm.py) beyond the x1e-4 factor.
- G. indep/ shares fm.py and covers 7 tests; correctly described now.
- H. "excludes"/"detected"/"first": no overclaim found. PRIOR_ART hedging is adequate.

### Verified
- N = 649, per-gas counts, 0 passes (primary, all variants). Bonferroni at alpha/N with exponential-tail extrapolation is sound and likely conservative; c* 16-18 is consistent with chi2_1 at 1.5e-5. Largest primary TS/c* 0.55 (S138 8.47/17.61), so the null result is robust to the threshold details.
- Limits are formally correct under the stated model (profile Delta chi2 2.71 one-sided); assumptions are listed in section 5.

No FATAL. The null result stands; the open issue is the wording of the A5 coverage evidence and that X95 is conditional on baseline absorption.

VERDICT: MINOR REVISION
