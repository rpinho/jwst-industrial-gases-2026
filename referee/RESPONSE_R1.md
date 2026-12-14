# Response to referee round 1 (clean-room Claude; verdict REVISE, no FATAL)

Codex, the planned referee, was out of quota until 12-18, so round 1 was a clean-room Claude session. That is the
same model family that did the analysis; it saw only the release bundle.

1. **Controls wording (MAJOR).** Agreed. REPORT, README and LAUNCH_FACTS now say that only C1 and C5 are pass/fail
   validations, call C3 a self-consistency check of the Monte Carlo, and list C2 and C4 as limitations.
2. **No MIRI positive control (MAJOR).** Agreed, and the check you proposed was run (amendment A5, post-outcome,
   written before running; `src/inject_real.py`, REPORT section 4b). Templates were injected into the real spectra and
   the whole pipeline rerun. The result changes the report: only 5 of 138 MIRI injections at the analytic X_det were
   detected (none of 43 in eclipse even at +1 dex), because the stepwise known-gas baseline absorbs much of a real
   band. We then also checked the limits before looking at any of that output: a gas injected at X95 stays inside the
   rerun limit in 451 of 458 tests (438 of 458 at +0.5 dex; misses 0.25-0.75 dex, flagged † in the tables). The report
   now presents X95 as upper limits and says the analytic X_det is optimistic, not a demonstrated sensitivity.
3. **C4 description (MAJOR).** Agreed; the instrument breakdown is now in the C4 row. One correction to the report:
   the two MIRI LRS excesses are S062 (WASP-107 b NO2) and S219 (K2-22 b SF6); S061 is NIRSpec. The S138 local p is
   now stated as a white-noise p next to its fake-molecule p of 0.18.
4. **Rocky limits from tests with no power (MAJOR).** Agreed. Table 2 has a caption saying so, and the headline,
   README and LAUNCH_FACTS say those tests could not reach the threshold at any abundance.
5. **Amendment honesty (MAJOR).** The header now says the freeze preceded every target-gas statistic on a survey
   spectrum apart from the A2 partial look, that amendment times are ours and the git log shows order only, and the
   NF3 noise cut is labelled outcome-informed (REPORT item 8, Table 2 caption, README).
6. "Most significant" now carries p_shift. 7. The tail extrapolation and the selection effects missing from the null
   are now item 12 of the self-attack; we did not tighten the test tolerances. 8. Criterion (a) resolution noted
   (item 12). 9. The 736 K vs 296 K cross-section caveat is now attached to the WASP-107 b headline; the deck caveat is
   in the README sentence; X_det is labelled "analytic" in the tables. 10. NF3 caveat in the Table 2 caption.
11. The stale unit comment in src/opac.py is fixed; the POSEIDON-path unit check is C5. We did not tighten
   test_xsc_band_strengths. 12. The eclipse model is now item 5b (not checked against a reference code). 13. The
   README says indep/ shares the forward model and covers 7 tests. 14. No change needed.
