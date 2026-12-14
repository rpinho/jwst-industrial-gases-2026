# Independent check of FREEZE sections 5-6 (primary variant)

`indep/check.py` was written from FREEZE.md and FREEZE_AMENDMENTS.md only. It uses `src/fm.py` (forward model) and
`work/spectra.pkl`, and does not read detect.py, stats.py, candidates.py or any results. All four spectra have
Rp >= 1.8 R_earth, so every case uses V_H2 with the deck at 0.1 bar (1e4 Pa). Run it with
`OMP_NUM_THREADS=1 .venv/bin/python indep/check.py` (about 30 s, 0.55 GB). Raw numbers are in `indep/results.json`.

Null: 1,000,000 draws of z ~ N(0, U U^T) per test (seed 20261213). The exponential tail is fitted to the top 1000:
t0 = the 1000th largest TS, beta = the mean excess over t0 (MLE). c* = t0 + beta ln(1e-3 / (0.01/1800)).

| spectrum | target (removed from known list) | known-gas columns chosen (Delta BIC) | chi2_nu | inflation | TS | logX_hat | logX95 | p_local | c* | passes |
|---|---|---|---|---|---|---|---|---|---|---|
| S003 WASP-39 b NIRSpec (FIREFLy) | CO2 (CO2) | HCN 1e-2 (-180.9), HCN 1e-6 (-100.1), H2O 1e-2 (-29.3), CO 1e-4 (-15.7) | 2.610 | 1.6157 | 37.76 | -7.50 | -7.25 | 3.8e-10 (tail) | 19.49 | yes |
| S010 WASP-39 b G395H (Alderson) | CO2 (CO2) | SO2 1e-6 (-95.4), HCN 1e-2 (-21.7), HCN 1e-4 (-38.3), CO 1e-2 (-25.5) | 1.466 | 1.2106 | 83.11 | -7.50 | -7.00 | 1.4e-21 (tail) | 18.91 | yes |
| S043 WASP-39 b MIRI LRS | SO2 (SO2) | none | 1.111 | 1.0539 | 5.08 | -8.25 | -7.75 | 0.0122 | 19.23 | no |
| S043 | SF6 | none | 1.111 | 1.0539 | 0.00 | none (TS=0) | -9.25 | 1 | 18.95 | no |
| S043 | CFC12 | none | 1.111 | 1.0539 | 0.017 | -10.25 | -8.75 | 0.45 | 19.33 | no |
| S152 K2-18 b MIRI LRS | NO2 | none | 1.073 | 1.0359 | 0.00 | none (TS=0) | -6.75 | 1 | 17.42 | no |
| S152 | CF4 | none | 1.073 | 1.0359 | 1.34 | -6.75 | -2.75 | 0.13 | 17.84 | no |

Each c* comes from its own Monte Carlo, so the spread (17.4-19.5) mixes the template geometry with MC noise in
beta (top 1000 points). About half of the null draws give TS = 0, as expected for a one-sided signal.
To check the projection shortcut, the scan was redone by brute force (a full refit at every X) for S003 CO2 and
S152 CF4. Inflation, TS and X_hat agree to the printed digits.

## Where the FREEZE text was ambiguous, and what this code does
1. **Legendre order cap.** "Each segment has >= 3 more points than columns" is read per segment, counting only that
   segment's Legendre columns: order = min(3, n_seg - 4). Segments with < 4 points get an offset only. Known-gas
   columns are not counted in this cap. The x variable is the segment's wavelength mapped to [-1, 1].
2. **The floor(n/5) cap** is read as a limit on the number of known-gas columns. It never binds here.
3. **One gas at several abundances.** Each (gas, X) template is a separate candidate, so the same gas can enter
   more than once (HCN twice in S003 and S010). The FREEZE does not forbid it. The excluded control gas is dropped at
   all three X.
4. **BIC step.** Delta BIC = chi2_new - chi2_old + ln n, computed with the archive errors (A1.4). The column with
   the lowest chi2 enters while Delta BIC < -10.
5. **chi2_nu dof** = n - rank(B) for the final baseline (Legendre plus chosen known-gas columns).
6. **Templates** are depth(H2 background + target at X) - depth(H2 background), with no known gases in the
   reference atmosphere. Known gases enter only as linear columns. The fm.lam_mask_for default padding is used, and
   bins are averaged with fm.bin_to.
7. **Profile minimum for X95.** "min chi2" includes X = 0, so it equals min(chi2(0), min over the grid). The search
   starts at X_hat, or at the bottom of the grid when TS = 0. The first grid X <= 0.1 with chi2(X) - min >= 2.71 is
   reported.
8. **logX_hat when TS = 0** is reported as none (the best fit is X = 0, below the grid).
9. **p_local** is the empirical (1 + #)/(1 + N) when TS < t0. Above t0 it is the tail fit, p0 exp(-(TS - t0)/beta).
   The FREEZE says the tail is used "beyond 1/N". Here the tail is used above the p0 = 1e-3 point, which affects
   only the first two rows, and both pass either way.

Note: numpy on this Mac prints spurious "divide by zero / overflow in matmul" RuntimeWarnings (Accelerate BLAS),
including inside fm.py. Every output is finite, and the brute-force cross-check agrees.
