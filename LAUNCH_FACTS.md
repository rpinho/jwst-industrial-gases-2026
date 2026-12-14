# LAUNCH_FACTS — alien_jwst_gases_1213 (industrial gases in public JWST exoplanet spectra)

Facts any announcement may use. Nothing else. Lane rule: nothing posted on X from this lane.

- Repo: https://github.com/rpinho/jwst-industrial-gases-2026
- DOI: 10.5281/zenodo.25191852 (https://doi.org/10.5281/zenodo.25191852)
- What: a pre-registered (frozen) search of every JWST transmission and eclipse spectrum in the NASA Exoplanet
  Archive (2026-12-13) for six industrial pollution gases: NO2, CFC-11, CFC-12, CF4, NF3, SF6, with per-planet limits.
- Sample: 352 spectra; 323 spectra of 75 planets cover at least one gas band; 649 tests.
- Result: no test passes the look-elsewhere threshold (family-wise alpha 0.01). No candidates.
- Most significant test: NO2, WASP-17 b NIRISS, white-noise local p 0.0017 (about 1.1 after the 649-test
  correction); 5 of 28 fake molecules do as well (p_shift 0.18). Not a near miss.
- Controls: CO2 in WASP-39 b passes in 7 of the 8 NIRSpec spectra covering 4.3 um; forward model within 6% of
  POSEIDON for CO2, H2O, SO2 band amplitudes. SO2 in MIRI and H2O inside single G395 segments are not recovered.
- Real-data injections (post-outcome, at the referee's request): an injection at the limit was hidden by the baseline
  in 7 of 458 tests (not a proof of 95% coverage; limits are nominal);
  only 5 of 138 MIRI injections at the analytic detectable abundance were detected. Say "upper limits", never
  "sensitivity" or "could have detected".
- Best 95% upper limits (H2 envelope, deck 0.1 bar), all WASP-107 b MIRI LRS, log10 mixing ratio: NO2 -9.25,
  CFC-11 -9.25, CFC-12 -9.5, CF4 -10.5, NF3 -9.25, SF6 -9.25.
- Rocky planets (N2, deck 0.1 bar): best CFC-12 limit 629x Earth 2019 (GJ 486 b), 1,990x (LHS 3844 b), both MIRI
  eclipse and conditional on an atmosphere existing; those tests had no power to detect at threshold. No rocky
  limit near Earth level; no rocky SF6 limit.
- Limits are model-dependent (deck at 1 mbar: about 2 dex weaker). CFC limits on hot giants are formal only.
- 33 of 18,172 fake-molecule tests exceed threshold against 0.28 expected (mostly NIRSpec, also NIRISS, NIRCam,
  MIRI); candidates had to beat every fake molecule.
- Prior work to credit: Lin et al. 2014; Haqq-Misra et al. 2022; Seager et al. 2023; Schwieterman et al. 2024;
  Lustig-Yaeger et al. 2023 (NO2/CFCs in Earth's real transmission spectrum). No earlier search of observed
  exoplanet spectra for these gases was found (not proof there is none).
- Review: blind AI referee (Claude, same model family as the analysis) in a clean room, two rounds; round 1
  REVISE (led to the real-data injections), round 2 MINOR REVISION with no fatal issues, fixed without a third round.
  Not peer-reviewed; no human astronomer has reviewed it.
- Made by: AI agents (Claude) did the analysis; Ricardo directed it.

Never say: "detected", "rules out", "could have detected", "sensitive to", "excludes industrial civilizations", "aliens", "first search" (unqualified),
"confirmed", "debunked".
