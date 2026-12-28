# Data files for note 15: GJ 1001BC = Gaia DR4 4996141155411984128

Gaia rows as retrieved from the ESA Gaia Archive on 2026-12-23 (UTC). "Derived" marks tables computed here. Lines that start with `#` in a
table are comments.

| file | content |
|---|---|
| `01_positions.csv` | position of C (fainter star) from B per epoch, with errors, reductions 3 and 4, north correction and residuals (derived from HST and VLT/NACO archive images; `rescale_positions.py`, residuals by `fit_orbit.py --omc`) |
| `02_gaia_dr4_transits.csv` | along-scan position per Gaia transit: weighted mean of the CCD observations that DPAC used, after a 4-sigma clip; the error is the larger of the formal error and the scatter (derived from the public DR4 epoch astrometry; 108 transits) |
| `03_positions_reductions_1_2.csv` | reductions 1 and 2 of largely the same frames, used only for the spread of the mass (derived). The HST rows of 2002 and 2003 are the published values of Golimowski et al. (2004), those of 2004 follow Pope et al. (2013) and Factor & Kraus (2022) |
| `04_gaia_dr4_nss_two_body_orbit.csv` | `gaiadr4.nss_two_body_orbit`, two rows (DPAC) |
| `05_gaia_dr4_gaia_source_A_and_BC.csv` | `gaiadr4.gaia_source` rows of GJ 1001A and BC (DPAC) |
| `06_gaia_dr4_spurious_signal.csv` | `gaiadr4.spurious_signal` rows (DPAC) |
| `07_gaia_dr4_exoplanet_candidate_and_nss_masses.csv` | the `gaia_exoplanet_candidates` and `nss_masses` rows of BC, side by side (DPAC; the 0.05 Msun is an assumed value there) |
| `08_fit_results.json`, `08_fit_results.txt` | all fits and tests of the note: values, formal errors, chi2, predictions (derived; `fit_orbit.py`) |
| `09_positions_reductions_5_6.csv` | reductions 5 and 6, made on 2026-12-26 with new code as checks; not used for the adopted orbit (derived) |
| `10_earlier_records.tsv` | 282 earlier papers, catalogue rows and repositories with the object or GJ 1001A, and what each holds. "Seen as search lines only" means that the repository itself was not opened |
| `11_positions_by_band.csv` | reductions 3 and 4 per night and band as measured, with the pixel scale each had used (derived) |
| `12_naco_north_and_sky_factor.csv` | north and scale of the NACO S27 frames that hold GJ 1001A and BC, and the refraction and aberration factor of each night (derived) |
| `13_visibility_paranal.csv` | highest altitude of the pair in a dark sky at Paranal and predicted separation, October 2027 to October 2028 (derived; `visibility.py`) |
| `14_positions_by_frame.csv` | reductions 3 and 4 per NACO S13 frame, with the ESO file name, light ratio and chi2 (derived). The weak night of June 2008 is not in it |
| `15_naco_s13_scale_nights.csv` | pixel scale and orientation of the S13 camera per night from star clusters against Gaia DR4 (derived) |
| `16_gaia_g_vs_orbit.csv` | G magnitude of the blend per Gaia transit (public DR4 epoch photometry, minus the median) with the separation, position angle and along-scan separation that the orbit of file 08 predicts for that transit (derived; added 2026-12-28; the code is not included; the three lines that start with # are comments and stand before the header line) |

**Total errors.** File 08 holds formal errors only. The total errors in the note add, in quadrature, the standard deviation of
reductions 1 to 4 (all with the same scale and north) and, for the mass, 0.0003 Msun for the common S13 scale error. For the
mass this is 0.0025, 0.0052 and 0.0003, together 0.0058, given as 0.006 Msun; for the period 0.30 and 0.14 d, together 0.33 d,
given as 0.4 d. With values that share most frames this remains partly a judgement.

**The reductions.** 1 and 2: older working reductions. 3: fit of the fringes in the Fourier plane with a free smooth transfer function (HST
NICMOS and 2013: image plane). 4: image plane, star image as a free sum of B-splines. 5: image plane, diffraction image of the telescope with
33 static aberration terms, one model for J, H and Ks of all NACO S13 nights. 6: power spectra of the raw frames, H and Ks together. The code
that made the positions from the frames is not included. The frames are public, at `https://dataportal.eso.org/dataPortal/file/<name>` with
the names of file 14, and at MAST for HST programmes 9485, 9990 and 10143.

**Archive images of the pair that were not used.** NACO S13 J frames of 5 June 2007 (079.C-0487; no position in our table); single NACO
acquisition frames of 23 September 2004 (073.C-0155, S27) and 14 November 2005 (076.C-0151, S13), not inspected; the NACO night of 16 September
2016 (098.C-0565, A. Cheetham), poor correction; the 2013 H frames and the set of 3 July 2013, no position; CFHT frames of 1999, not inspected.
The NACO S13 frames of 8 December 2003 and 8 June 2004 are centred on GJ 1001A, and BC lies outside the field.

**Frames behind the pixel scale.** Archive S13 frames of 47 Tuc, omega Cen and M4 from ESO programmes 073.D-0652, 075.D-0149, 076.D-0458,
077.D-0006, 078.C-0249, 078.D-0027, 078.D-0099, 079.C-0106, 079.D-0041, 083.C-0150, 083.C-0576, 084.C-0364, 380.D-0251, 382.C-0329 and
482.L-0793, with Gaia DR4 positions. For the differences between the filters also frames of Terzan 5 (077.D-0230) and Orion (074.C-0575,
074.C-0637, 079.C-0216).

Credit: Gaia DR4, ESA/Gaia/DPAC (Gaia Collaboration 2026, doi:10.57780/esa-da4c46f). Images: ESO Science Archive Facility and MAST (STScI), taken
by the teams named in the note. These rows remain under their providers' terms.
