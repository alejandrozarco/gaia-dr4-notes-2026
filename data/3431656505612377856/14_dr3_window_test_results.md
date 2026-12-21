# Note 7 (Gaia DR4 3431656505612377856): DR3-window test of the DR4 orbit

Run 2026-12-21 (UTC) under the rule in `../rule.txt` (sha256 3dead5c7…a901a, checked before and after the runs). Every number below
is in the files named in brackets (all in `out/` unless a path is given). Code in `code/`, run on enzo with the system python3
(numpy 1.26, scipy 1.11, astropy 6.0), nice 19, one thread, at most 2 processes. Internal working result; nothing outward.

## Result in one paragraph

Primary verdict by the rule: **S (consistent)**. With the star's own 24 DR4 transits in the DR3 window, the catalogue orbit predicts
DR3 minus DR4 of -5.02 mas in parallax, -4.45 and +8.16 mas/yr in pmra and pmdec. DR3 shows -3.76, -7.25 and +6.49. That gives
z = +1.01, -1.93 and -1.69. Without the orbit the same differences would be z0 = -3.17, -5.55 and +7.46. The observed DR3 excess noise
(6.01 mas) is below the predicted proxy (median 8.78, 2.5-97.5 % 8.29-9.28 mas) but inside the rule's band [4.15, 18.57].

Limits on what this shows:
- Two post-hoc checks show the result depends on which transits DR3 used. Leaving out one of 13 visits turns the verdict into C
  for 2 visits and into N for 3. DR3's own transit list cannot be checked here.
- Secondary run D (DR2 window) gives **C**. This comes from the rule's excess-noise criterion: DR2 published 0.0 mas. But DR4's own
  data in that window, fitted the same way, also need no excess noise. The pmdec value in D also has z = +4.17.
- Run B (orbit without 2016) and run C (random sampling) give S. DR3 does not clearly favour the no-2016 orbit over the catalogue
  orbit.

## Inputs and queries

- DR4 orbit row, DR4 gaia_source row, epoch astrometry: copies in `src/` of note 7's data files 01 and 03 and the epoch XML. The
  hashes are in [input_sha256.txt]; the epoch copy is identical to the repository file.
- Gaia TAP queries, anonymous, all logged in [sources.txt]:
  - DR3 row [dr3_gaia_source_row.csv]: parallax 6.527 +- 1.0518, pmra 86.593 +- 1.2435, pmdec -92.284 +- 0.8155, AEN 6.011 mas
    (sig 17.8), RUWE 1.686, astrometric_n_good_obs_al 208, matched transits 24, 5-parameter solution (params 95).
  - DR2 match via gaiadr3.dr2_neighbourhood: the same source id [dr3_dr2_neighbourhood.csv].
  - DR2 row [dr2_gaia_source_rows.csv]: 5-parameter solution (params 31). Parallax 9.178 +- 0.6616, pmra 80.352 +- 1.8581,
    pmdec -117.619 +- 1.5801, AEN 0.000, n_good_obs_al 119.
  - TAP_SCHEMA descriptions of the DR4 orbit columns [dr4_nss_tbo_column_descriptions.csv].
- DR4 single-star reference (rule): parallax 10.290 +- 0.545, pm (93.842 +- 0.393, -98.769 +- 0.298) [sim_results.txt].
- No downloads. No web searches.

## Validation of the machinery [validation.txt]

- **V1.** Subtract the catalogue orbit (central values, bare_deep orbit.py Thiele-Innes and time conventions) from all 486 used CCD
  abscissae, then fit 5 parameters with weights 1/(sigma^2 + 0.760^2):
  - result: parallax 10.201 +- 0.426, pmra 93.744 +- 0.273, pmdec -98.753 +- 0.226;
  - that is -0.16, -0.25 and +0.05 catalogue sigmas from the catalogue values: **PASS** (criterion: within 1 sigma);
  - chi2 607, against 2985 without the orbit;
  - control: the orbit with the wrong sign gives parallax 5.12 and chi2 9656, so the check can fail;
  - variants: note 7's jitter 2.25 gives -0.19, -0.43, +0.17 sigma. Per-transit means with equal weights give -0.37, -1.79, +1.07
    sigma (this weighting shifts pmra).
- **V2.** A 5-parameter fit with no orbit (weights 1/sigma^2) gives parallax 7.725 +- 0.416 and pm (90.94, -99.05), chi2 2985. This
  equals note 7's single-star fit (7.7 mas). Per-transit means with equal weights give 5.98 mas.
- **V3.** Run C's parallax factors (t4_dr3sim.py formula, astropy built-in Earth ephemeris) at the real transit times and angles agree
  with the file's parallax_factor_al to 0.0042 rms (largest difference 0.0073; scale 1.009, which fits Gaia being at L2).
- **Correlation vector** [decode_corr.txt, corr_decoded_C7.txt]:
  - The archive says only "upper triangle, column-major". The ten leading entries equal gaia_source's astrometric correlations.
  - The order of the seven orbital parameters was inferred by matching the matrix against the same Campbell model fitted to the
    epoch data, over all 5040 orders.
  - Best order: slots 5-11 = a0, omega, Omega, inc, e, P, Tp, with an rms difference of 0.015. The runner-up (0.019) only swaps omega
    and Tp, which correlate at r = 0.997. Accepted by the criteria fixed beforehand (deviations_log E2).
  - This order is inferred from the data, not from DPAC documentation.

## Sampling used (primary) [sim_results.txt, sampling_dr3_window.csv, inspect_epochs.txt]

- The DR3 window holds 26 of the file's 58 transits. Two of them, at 2014.786 and 2016.321, are empty in DR4: masked abscissae,
  scan angles and parallax factors. The other **24** transits all have used CCD observations, 211 in total. Both counts are close to
  DR3's own (24 matched transits, 208 good observations).
- Time: earliest usable transit 2015.227, latest 2017.341. The span is **772.4 d**, in 13 visits (transits closer than 1 d). The window
  itself runs from 2014.56 to 2017.40.
- Scan angles, modulo 180 deg:
  - values: 19, 19, 26, 27, 27, 31, 31, 40, 43, 44, 44, 45, 45, 135, 135, 135, 138, 138, 140, 140, 166, 166, 167, 167;
  - per 30-deg bin: 5, 8, 0, 0, 7, 4;
  - largest gap 90 deg (none between 45 and 135); mean resultant length of 2 theta 0.38 (0 = even spread, 1 = one direction).
- Parallax factors from -0.707 to +0.707.
- Orbit draws:
  - 400 draws, multivariate normal in the seven Campbell parameters with the decoded correlations, seed 20261221;
  - e is clipped at 0 in 15 draws; none dropped;
  - the parallax bias of -0.0476 mas is subtracted as in note 7 (it does not enter the along-scan displacement).
- Fit and AEN proxy:
  - 5-parameter fit with equal weights, reference epoch J2016.0;
  - AEN proxy = rms of the residuals times sqrt(ntr/(ntr-5)).

## Primary: predicted vs observed (DR3 minus DR4) [sim_results.txt, sim_primary_draws.csv]

| quantity | pred p2.5 | p16 | p50 | p84 | p97.5 | observed | denominator | z | z0 (no orbit) |
|---|---|---|---|---|---|---|---|---|---|
| d_parallax (mas) | -5.623 | -5.321 | -5.016 | -4.615 | -4.154 | -3.763 | 1.237 | **+1.01** | -3.17 |
| d_pmra (mas/yr) | -5.634 | -5.129 | -4.454 | -3.883 | -3.228 | -7.249 | 1.446 | **-1.93** | -5.55 |
| d_pmdec (mas/yr) | 7.291 | 7.722 | 8.155 | 8.669 | 9.172 | 6.485 | 0.990 | **-1.69** | +7.46 |
| AEN (mas) | 8.294 | 8.526 | 8.776 | 9.014 | 9.283 | 6.011 (DR3) | - | - | - |

AEN predicted p5 = 8.360. Verdict per the rule:
- all three |z| <= 3 (largest 1.93);
- observed AEN 6.011 inside [p2.5/2, 2 x p97.5] = [4.147, 18.567];
- the excess-noise contradiction is not met (6.011 is not below 0.25 x p5 = 2.090);
- result: **S**. chi2 = sum z^2 = 7.61.

The observed AEN is 0.68 times the predicted median and lies below the predicted 2.5 % point [summary_numbers.txt]. The rule's
factor-2 band allows this. The extra check below shows that the proxy runs higher than an AGIS-like excess noise for the same data.

Sensitivity, independent orbit draws as in bare_deep orbit.py [sim_primary_indep_draws.csv]: S, z = +0.54, -0.60, -0.41,
chi2 0.81. Without the correlations the predicted pm spread is about eight times wider (16-84 % of d_pmra: -8.49 to +1.85, against -5.13 to
-3.88). This shows
how much the decoded correlations narrow the prediction.

## Secondary runs

**B, the orbit refitted without the six 2016 transits** [runB_results.txt, runB_*_draws.csv]
- The refit with note 7's fold_test.py fit (copied) reproduces data file 10 exactly:
  - "drop 2016": P 993.8 +- 25.0, e 0.14, a0 17.26, i 78.6, parallax 11.28 +- 0.67, jitter 2.52;
  - "all": P 952.3, a0 18.33, parallax 10.21.
- Draws: 400 from the full 12-parameter covariance, numerical Jacobian. The reference is the refit's own parallax and pm (11.279,
  92.504, -100.020; errors 0.745, 0.689, 0.659), fixed before the run (E5).
- Result: **S**. z = +0.20, -1.89, -1.54; chi2 **5.98**. AEN proxy median 8.19 (6.86-12.55).
- With the DR4 catalogue reference (variant): S, z = +0.88, -2.45, -2.20, chi2 11.63.
- Like-for-like check: the same code on all data (B0, note 7's all-data refit) gives S with chi2 7.09 (own reference) and 7.43
  (catalogue reference).
- chi2 comparison asked by the rule:
  - catalogue orbit 7.61;
  - no-2016 orbit 5.98 (own reference) or 11.63 (catalogue reference);
  - B0 7.09.
- The differences are a few units of chi2 for three numbers, and the no-2016 prediction is wider. DR3 does not clearly favour either
  orbit.

**C, random DR3-like sampling** (t4_dr3sim.py scheme) [sim_results.txt, sim_C_draws.csv]
- Setup: N = round(208/9) = 23 transits per sampling, a new sampling for each of the 400 draws.
- Predicted medians and 16-84 % ranges:
  - d_parallax -1.54 (-4.79 to +1.56);
  - d_pmra -4.58 (-8.41 to -0.88);
  - d_pmdec -3.41 (-8.09 to +0.53);
  - AEN 8.84 (2.5-97.5 %: 5.91-11.87).
- Result: z = -0.66, -0.67, +2.25 and verdict **S**, but only because the spreads are wide.
- The predicted pmdec median even has the opposite sign to the primary (+8.16). So the outcome depends strongly on the real
  sampling, which is what C was meant to show.

**D, DR2 window (JD 2456863.9375-2457531.5) against the DR2 row** [sim_results.txt, sim_D_draws.csv]
- DR2 has a 5-parameter solution, so D was run.
- Sampling: 12 usable transits from 2015.227 to 2016.268, 380.3 d, 7 visits. Angles 31-45 and 135-140 deg (bins 0, 7, 0, 0, 5, 0).
- Predicted vs observed:

| quantity | pred p2.5 | p16 | p50 | p84 | p97.5 | observed (DR2 - DR4) | z | z0 |
|---|---|---|---|---|---|---|---|---|
| d_parallax | -1.055 | -0.744 | -0.316 | 0.113 | 0.582 | -1.112 | -0.83 | -1.30 |
| d_pmra | -19.330 | -17.854 | -16.626 | -15.352 | -14.044 | -13.490 | +1.38 | -7.10 |
| d_pmdec | -29.536 | -28.349 | -27.148 | -26.014 | -24.941 | -18.850 | **+4.17** | -11.72 |
| AEN | 1.299 | 1.663 | 2.022 | 2.410 | 2.626 | 0.000 (DR2) | - | - |

- Verdict by the rule: **C**. The cause is the excess-noise criterion: predicted median 2.02 >= 0.5 and observed 0.000 below
  0.25 x p5 = 0.354. pmdec is at z = +4.17, between the S and C thresholds. chi2 20.02.
- The orbit predicts the large DR2 minus DR4 pm offsets in direction and most of their size: z0 = -7.10 and -11.72 without the
  orbit. It over-predicts the pmdec offset by 8.3 mas/yr.

## Extra checks (not in the rule, no threshold; E9 fixed before the runs, E10 and E12 added after seeing the results)

- **E9, DR4's own abscissae in the DR3 window** [sim_results.txt]:
  - 5-parameter fit, per-transit means with equal weights: parallax 4.73, pm (88.26, -89.40). That is DR4 catalogue +(-5.56, -5.59,
    +9.37), close to the predicted -5.02, -4.45, +8.16, and DR3 +(-1.80, +1.66, +2.89).
  - CCD level with weights: parallax 4.19 +- 0.52, pm (87.38, -89.13), chi2 605 for 206 dof.
  - Excess noise that brings chi2/dof to 1: **6.54 mas** (DR3 published 6.01). The AEN proxy on the same data is 8.17 mas.
  - So the proxy runs about 25 % above an AGIS-like excess noise here, which accounts for most of the gap between the DR3 AEN and
    the predicted proxy.
  - These data are the ones the DR4 orbit was fitted to, so the agreement with the prediction is expected and not independent.
- **E10, primary with one visit left out** [loo_visits.txt]:
  - Verdicts over the 13 visits: S for 8, N for 3, C for 2.
  - Leaving out 2015.227 gives C with z (-5.43, -8.39, -7.15).
  - Leaving out 2015.295 gives C with pmdec z -6.80.
  - z ranges: parallax -5.43 to +3.88, pmra -8.39 to +3.27, pmdec -7.15 to +2.12.
  - The prediction depends strongly on the transits at the start of the window. DR3 may also have used the 2014.786 transit, which is
    empty in DR4.
- **E12, DR2 window** [extra_dr2.txt]:
  - DR4's own abscissae in the DR2 window, fitted at CCD level, give chi2 82 for 100 dof and an excess noise of **0.00 mas** (median
    CCD error 4.98 mas). DR2's published AEN of 0.0 is therefore what DR4's data give in that window too.
  - The AEN proxy on the real per-transit means is 1.68 mas (predicted median 2.02), well below the per-CCD noise of about 5 mas. D's
    C therefore comes from comparing a noise-free proxy with a published value limited by the per-CCD noise, not from data that
    disagree on the noise.
  - The same data give pm (77.47, -121.46), close to DR2's (80.35, -117.62).
  - D with one visit left out: C in all 7 cases.

## Deviations from the rule and interpretations (full text with times: [deviations_log.txt])

- **E1. Primary sampling.** The 24 transits with data. The two empty transits cannot be used: no angle, no parallax factor.
- **E2. Correlations.** The row gives them, but the archive does not give the order of the orbital part. The order was decoded
  against a refit by criteria fixed before decoding, and accepted. Primary draws use the decoded correlations; independent draws are
  reported as a sensitivity. DR4's astrometric parameters are not drawn: the rule's z carries sigma_DR4 separately. The correlation
  between the DR4 parallax/pm and the orbit is not propagated.
- **E3. Parallax bias.** Subtracted as in note 7. It has no effect on the predictions, and observed differences use DR4 10.290 as the
  rule states.
- **E5. Run B reference.** Run B uses its own refit's parallax and pm as the reference. The rule does not say which reference to use;
  the catalogue-reference variant and the all-data B0 are also given.
- **E6/E7. Runs C and D.** As the rule describes. DR2 AEN 0.0 is used as published.
- **E8. Validation.** Criteria are as above.
- **E9-E12. Extras.** Not in the rule. E10 and E12 are post hoc, and so labelled. E11 (post hoc remark, no change made): B's
  Thiele-Innes plus (P, e, T0) draws are linearized, which widens B's and B0's spreads somewhat.
- **Log times.** Three entry times in deviations_log.txt were typed wrong (late) when written. A correction with the file times is
  appended there; the order of decisions and runs is unchanged.
- **Script name.** On enzo the original validation script, `validate.py`, failed at import because it clashed with a system module. It
  was renamed (to `code/_renamed/validate.py.old`) and the checks ran as `v_checks.py`; no result came from the failed start.

## Limits

- DR3 and DR4 share the DR3-window data. This tests whether the DR4 orbit agrees with DR3's processing, not with independent data
  (rule).
- DR3's exact transit list is unknown. E10 shows the verdict can change with one visit.
- The correlation order is inferred, not documented.
- The AEN proxy is approximate and runs high against AGIS-like excess noise (E9, E12).
- DR3 and DR2 used different attitude, calibration and weighting.
- An S verdict does not show that the companion is dark or massive. Run D's C rests mainly on the excess-noise criterion; see E12.

## Files

- `out/`:
  - results: sim_results.txt/.json, runB_results.txt/.json, summary_numbers.txt;
  - per-draw predictions: sim_*_draws.csv, runB_*_draws.csv;
  - checks: validation.txt, decode_corr.txt, loo_visits.txt, extra_dr2.txt;
  - inputs: sampling_*.csv, transits.csv, rows *.csv;
  - logs: deviations_log.txt, sources.txt.
- `code/`: n7common.py, q_rows.py, epoch.py, inspect_epochs.py, sim.py, v_checks.py, decode_corr.py, main_sim.py, runB.py,
  loo_visits.py, extra_dr2.py, collect.py, plus unchanged copies of bare_deep_copy/{t4_dr3sim,orbit,common}.py.
- The enzo mirror is at work/.
