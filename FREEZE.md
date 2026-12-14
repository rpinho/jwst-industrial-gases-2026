# FREEZE — industrial-gas technosignatures in public JWST exoplanet spectra

Frozen 2026-12-13, before any gas statistic, fit or template comparison was computed on any exoplanet spectrum.
What had been seen before freezing: the archive metadata table (planet names, instruments, references, point
counts), the column headers of the 352 downloaded files, and the first ~30 rows of one WASP-39 b NIRSpec PRISM
file (the positive-control planet) while checking the download path. No residuals, no fits.

## 1. Hypothesis and question
H1: at least one public JWST transmission or eclipse spectrum of a transiting exoplanet contains the absorption of
one of six industrial gases: NO2, CFC-11 (CCl3F), CFC-12 (CCl2F2), CF4, NF3, SF6.
Question 2 (the main deliverable whatever H1's answer): for each planet, which abundance of each gas could the
public data have detected, and which abundance does the data exclude?
H0: no such absorption; any apparent band is noise, a known gas, or a reduction systematic.

## 2. Data
- Every JWST spectrum of type Transmission or Eclipse in the NASA Exoplanet Archive Atmospheric Spectroscopy table
  (TAP table `spectra`, facility like '%James%'), pulled 2026-12-13: 352 spectra (276 transmission, 76 eclipse),
  ~90 planets. Each keeps its archive file path, reference and bibcode (provenance table `data/spectra/PROVENANCE.csv`).
- Direct-imaging spectra (61) are out of scope (no transit geometry; a different model).
- Not used: MAST HLSPs and paper supplements that are not in the archive table. Listed in STATUS.md as not searched
  if not added later by amendment. Reason: one uniform, versioned source with provenance first.
- Planet and star parameters: NASA Exoplanet Archive `pscomppars`, same day.
- Spectrum quantity: transit depth (PL_TRANDEP, %, or PL_RATROR squared if depth is missing); eclipse depth
  (ESPECLIPDEP). Error = mean of |ERR1| and |ERR2|. Points with a limit flag or no error are dropped.
- Segments: a spectrum is split into segments at wavelength gaps > 5 x the median bin spacing (detector gaps, order
  overlaps). Each segment gets its own baseline (below), so detector offsets cannot fake a band.

## 3. Opacities (versions)
- CFC-11, CFC-12, CF4 (CFC-14), SF6: HITRAN 2012 infrared absorption cross-sections (Harrison et al.; files
  CFC-11_IR00.xsc, CFC-12_IR00.xsc, CFC-14_IR01.xsc, SF6_IR00.xsc from the CfA HITRAN2012 IR-XSect directory,
  downloaded 2026-12-13). The (T, P) set used: the one whose T is nearest the model temperature, and among those the
  highest pressure (bands at JWST resolution are pressure-insensitive). T is clamped to the files' range.
- NF3: Totterdill et al. 2016 (ACP 16, 11451), supplement, 296 K, 760 Torr, 0.1 cm-1.
- NO2 and all known gases used in baselines and controls: POSEIDON opacity database v1.3 (Zenodo 19595136, the
  `Opacity_database_v1.3.hdf5` file already on disk), cross-section at log P = -2 (10 mbar), linear interpolation in
  T. CIA (H2-H2, H2-He, N2-N2) from the same record's CIA file.
- Opacity sampling on a grid uniform in ln(nu) at R = 10,000 from 0.5 to 13 um; model depths are computed on that
  grid and then averaged over each data bin's [lambda - bw/2, lambda + bw/2].
- Cross-sections outside a gas's measured range are zero (CFC files cover only their measured bands).

## 4. Forward model (own code, `src/fm.py`)
- Isothermal at T = archive pl_eqt (if missing: T_eff sqrt(R*/2a)); gravity from archive mass and radius (if mass
  missing: M = R^3.7 for R < 1.5 R_earth, else M = 2.7 R^1.3, in Earth units; flagged in the table).
- 120 layers, log-uniform from 10 bar to 1e-8 bar, hydrostatic with constant g... altitude from the ideal-gas
  hypsometric relation with g(r) = g0 (Rp/r)^2. Reference: Rp (archive) at the cloud-top pressure P_c.
- Transmission: chord optical depth by the standard path-length matrix; depth = (R_eff/R*)^2. Eclipse: see §4b.
- Background gases and variants (V):
  - V_H2 (primary for Rp >= 1.8 R_earth): H2/He 85/15, mu = 2.33, H2-H2 + H2-He CIA, Rayleigh.
  - V_N2 (primary for Rp < 1.8 R_earth): N2, mu = 28, N2-N2 CIA, Rayleigh.
  - V_H2 is also run for Rp < 1.8 (optimistic, light-envelope case); V_N2 is not run for Rp >= 1.8.
  - Opaque gray cloud deck (or surface) at P_c: primary 0.1 bar; variants 1 bar and 1 mbar.
  - Masked variant V_mask (H2 cases only): background adds H2O 1e-3, CH4 1e-5, CO2 1e-5, so overlapping bands of
    common gases reduce the target band.
- Target gas: uniform volume mixing ratio X above P_c. X grid: log10 X from -12 to -1 in 0.25 dex.
- Template t_X = depth(with gas X) - depth(without gas), binned to the data.

### 4b. Eclipse spectra
- Same layers. T(P) = T_s (P/P_c)^0.19 above P_c (dry adiabat for N2/H2-ish gamma ~1.4 , kappa = 0.19 rounded),
  floored at T_skin = T_s / 2^0.25. Below P_c: an opaque surface/deck at T_s. T_s = the median brightness
  temperature of the spectrum (ESPBRITEMP if given, else inverted from the depths with a T_eff blackbody star).
- Emission by the two-stream/diffusivity approximation (mu = 1/1.66), star = blackbody at T_eff.
- Template = Fp/Fs(with gas) - Fp/Fs(no gas). Only absorption (negative) templates are tested; an inversion would
  be missed and that is stated.

## 5. Statistic (detection)
For each spectrum s, gas g, variant v:
- Baseline design matrix B: per segment, Legendre polynomials of order 0..3 in wavelength (order capped so each
  segment has >= 3 more points than columns; segments with < 4 points get only an offset), plus known-gas columns
  chosen by forward stepwise selection on the data (before any target gas enters): candidate columns are the
  templates of H2O, CH4, CO2, CO, SO2, NH3, H2S, HCN, C2H2, OCS at X = 1e-6, 1e-4, 1e-2 (same variant), added one at
  a time while Delta BIC < -10, at most floor(n/5) columns, coefficients unconstrained.
  The target gas itself is never a candidate (and for the positive control the control gas is removed from the list).
- Errors are inflated by sqrt(max(1, chi2_nu)) of the baseline-only fit.
- Physical-abundance scan: chi2(X) = min over baseline coefficients of |(d - t_X - B c)/sigma|^2.
  TS = max_X [chi2(0) - chi2(X)] (>= 0). X_hat = argmax.
- Parallel code path (swarm): free amplitude A >= 0 on the best X's template shape (matched filter):
  TS_A = (max(0, a))^2 / var(a) with a the GLS amplitude.

## 6. Significance, threshold and look-elsewhere
- Null distribution per (s, g, v) by Monte Carlo: 20,000 Gaussian realisations of the baseline-only best fit with
  the inflated errors, analysed with the identical scan (the statistic is linear-quadratic in d, so this is exact
  and cheap). Local p = (1 + #{TS_sim >= TS}) / (1 + N); extrapolated beyond 1/N with a fitted exponential tail
  (reported as such).
- Second null (systematics): the same test with each gas template stretched in wavelength by factors
  (1 + s), s in {+-0.04, +-0.06, ..., +-0.30} (26 fake molecules per gas). p_shift = fraction of fake-molecule TS
  >= real TS.
- Look-elsewhere: N_tests = (number of spectra with any template variance in their coverage) x (gases with
  coverage), counted in the primary variant only. Family-wise alpha = 0.01: candidate requires p_local < 0.01 /
  N_tests (Bonferroni). Variants are robustness checks, not extra trials.
- A **candidate** must also: (a) have p_shift = 0 (beats every fake molecule in its spectrum); (b) keep
  TS above threshold in every variant whose template has coverage; (c) survive the alternative-species test: no
  single other species in the POSEIDON v1.3 list (all molecules, as an added column at its best of 3 abundances)
  reduces chi2 by >= 0.5 x TS when used instead of the target; (d) not be contradicted by another public spectrum of
  the same planet covering the same band at equal or better sensitivity (its 95% limit below X_hat).
- Anything passing (a)-(d) is reported as a candidate for follow-up, not a detection. Failing any is reported
  with the reason.

## 7. Limits
- Data limit: X95 = the smallest X on the grid with chi2(X) - min chi2 >= 2.71, above X_hat (one-sided 95%
  profile likelihood); "none" if no X <= 0.1 is excluded.
- Sensitivity: injection-recovery. Inject t_X into the real spectrum plus a fresh Gaussian noise draw at the
  inflated errors around the baseline best fit; 200 trials per X on a 0.5 dex grid; X_det = lowest X where >= 50%
  of trials pass the global threshold of §6 (local p via the same null tables). Reported per spectrum.
- Per planet: the best (lowest) X95 and X_det over that planet's spectra, per variant. Spectra are not combined
  (different reductions of the same visit are not independent).
- Earth-today multiples (rocky planets, V_N2 only), using IPCC AR6 WG1 Table 2.2 global means for 2019:
  CFC-11 226.2 ppt, CFC-12 503.1 ppt, CF4 85.5 ppt, SF6 9.95 ppt, NF3 2.05 ppt. NO2 has no well-mixed Earth value;
  it is given as VMR and compared with a 0.1-1 ppb column mean only in prose.

## 8. Controls (run first; the survey counts only if they pass)
- C1 positive (must pass): CO2 in WASP-39 b, every archive NIRSpec spectrum covering 4.2-4.4 um, with CO2 removed
  from the known-gas list: must pass the global threshold in >= 1 spectrum, else METHOD_VALIDATED = false.
- C2 positive (informative): SO2 in WASP-39 b (MIRI LRS 7.7 um band; NIRSpec 4.05 um). H2O and CH4 as targets in
  WASP-39 b / WASP-80 b / K2-18 b. Reported whatever the outcome.
- C3 injection: §7's injections at the X where the expected TS is 2x threshold must be recovered in >= 90% of trials
  (per spectrum class); else the limits for that class are flagged.
- C4 null: fake molecules (§6) over all spectra: the number exceeding the global threshold is reported against the
  expected (alpha x number of fake tests); an excess flags systematics and the shifted-template p is then binding.
- C5 code check: the forward model against POSEIDON 1.4 (bio_iso_checks_1213 install) for a CO2 H2 atmosphere on
  WASP-39 b: band amplitude within 15%. Failure is fixed before the survey (amendment) or disclosed.

## 9. Outputs
PROVENANCE.csv; controls report; candidates table (with the (a)-(d) verdicts); limits table per planet x gas x
variant; REPORT.md; tests. Amendments after this point go to FREEZE_AMENDMENTS.md with the time and what had been
seen.
