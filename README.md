# Industrial-gas technosignatures in public JWST exoplanet spectra (NO2, CFCs, CF4, NF3, SF6)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25191852.svg)](https://doi.org/10.5281/zenodo.25191852)

The question: does any public JWST transmission or eclipse spectrum show the absorption of an industrial pollution
gas (NO2, CFC-11, CFC-12, CF4, NF3, SF6)? And for each planet, how much of each gas do the data exclude?

We ran one frozen test over every JWST transmission and eclipse spectrum in the NASA Exoplanet Archive on 2026-12-13:
352 spectra, of which 323 (75 planets) cover a band of at least one gas, 649 tests in all. Each test fits a
per-segment polynomial plus known gases (H2O, CO2, CH4, SO2 and others), then scans the abundance of the target gas
through our own forward model. The threshold comes from a million-draw null per test, corrected for the 649 tests.

## What we found

**No industrial-gas signal.**
- No test passes the threshold (family-wise alpha 0.01), in the primary model or in any variant. There are no
  candidates. The most significant test, NO2 in a WASP-17 b NIRISS spectrum, has white-noise local p = 0.0017, about
  1.1 after the correction for 649 tests, and 5 of its 28 wavelength-shifted "fake molecules" do as well.
- CO2 in WASP-39 b passes in 7 of the 8 NIRSpec spectra that cover 4.3 um. Weaker known bands are not all recovered
  (SO2 in MIRI, for example).
- Best 95% upper limits, all from WASP-107 b MIRI transits, assuming an H2 envelope, one temperature and a cloud deck
  at 0.1 bar, as log10 volume mixing ratio: NO2 -9.25, CFC-11 -9.25, CFC-12 -9.5, CF4 -10.5, NF3 -9.25, SF6 -9.25.
  Each is the best of several WASP-107 b spectra, and for the CFCs, CF4 and SF6 at 736 K it is a formal number.
- We injected each gas into the real spectra at its limit and reran everything. The baseline hid the injection (rerun
  limit below the truth) in only 7 of 458 tests, but that is not a proof of 95% coverage: the limits are nominal and
  assume the baseline of known gases doesn't absorb a real band. Detection is another matter. Only 5 of 138 MIRI injections at the
  frozen "detectable" abundance were detected, because the baseline of known gases soaks up much of a real band. So
  these are upper limits, not the levels the survey would have detected. That check was added after the result, at
  the referee's request.
- Rocky planets are far from Earth levels. The best are CFC-12 below 629 times Earth's 2019 level on GJ 486 b and
  below 1,990 times on LHS 3844 b, both from MIRI eclipses and both assuming an N2 atmosphere exists. Those tests
  could not have detected the gas at any abundance; the limits come from a shallow likelihood. No rocky planet has a
  limit near Earth's level for any gas, and none has an SF6 limit at all.
- 33 of 18,172 wavelength-shifted "fake molecule" tests cross the threshold (0.28 expected), mostly in NIRSpec but
  also NIRISS, NIRCam and MIRI. So the white-noise null misses real structure; a candidate would have had to beat
  every fake molecule.

## What this is and isn't

- **It is not peer-reviewed.** An AI referee (Claude, the same model family that did the analysis) checked it in a
  clean room over two rounds. The first asked for the real-data injections; the second asked for minor revisions,
  with no fatal issues (see `referee/`).
- **The amendment times are ours.** The git log shows their order, not proof of what was seen when. A2 changed the
  NF3 cross-section after a partial look at 34 spectra, and the whole survey was rerun.
- **The limits depend on the model.** Isothermal, a gray cloud deck, one mixing ratio. Moving the deck from 0.1 bar
  to 1 mbar weakens the limits by about 2 dex. For hot giants the CFC limits are formal: those gases would not
  survive there, and the lab cross-sections were measured near room temperature (WASP-107 b is at 736 K).
- **The polynomial baseline absorbs broad bands**, so the test is conservative for them.
- **Only the archive table was searched.** MAST high-level products and paper supplements that are not in it were not.
- **Prior work:** detectability with JWST has been modelled (Lin et al. 2014; Haqq-Misra et al. 2022; Schwieterman et
  al. 2024), and Lustig-Yaeger et al. 2023 retrieved NO2 and CFCs from Earth's own transmission spectrum. We did not
  find a search of observed exoplanet spectra for these gases, but that is not proof there isn't one. See
  `PRIOR_ART.md`.

![95% upper limits vs planet temperature](results/fig_limits.png)

## Files

- `REPORT.md`: the full write-up, with the controls, limits tables and the self-attack list. `PRIOR_ART.md`: what exists.
- `FREEZE.md`: pre-registration. `FREEZE_AMENDMENTS.md`: A1 (implementation details, before any survey statistic),
  A2 (an NF3 reader bug found after a partial look at 34 spectra; the whole survey was rerun), A3 and A4 (compute and
  robustness only).
- `GIT_HISTORY_WORKING_REPO.txt`: the working repository's commit log with times. It shows order, not proof of what
  was seen when.
- `src/`: code. `tests/`: 12 tests, including the forward model against POSEIDON. `indep/`: an independent
  reimplementation of the statistic from the FREEZE text. It shares our forward model and reproduces the 7 tests it
  checked.
- `results/`: every test (`tests_all.csv`), limits per planet, gas and model (`limits_by_planet.csv`), summary and figure.
- `data/spectra/PROVENANCE.csv`: every spectrum with its paper, bibcode and sha256. The spectra and per-test products
  are in the Zenodo archive, not in git.
- `referee/`: referee reports and our responses. `ACKNOWLEDGMENTS.md`: data and opacity credits.

## Credits

- **Data:** the NASA Exoplanet Archive and the JWST teams whose spectra it hosts (each listed in `PROVENANCE.csv`).
  Opacities from HITRAN, Totterdill et al. 2016 and the POSEIDON database. Details in `ACKNOWLEDGMENTS.md`.
- **How it was made:** AI agents (Claude) did the analysis; I directed it.

License: CC-BY-4.0 for this repository's original code, text and derived tables.
