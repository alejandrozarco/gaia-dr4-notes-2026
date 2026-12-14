# Data files for note 1: Gaia DR4 1565090038328509696

Rows as retrieved on 2026-12-03 (UTC); derived tables were computed from these rows. "Derived" marks tables computed here.

| file | content |
|---|---|
| `01_gaia_dr4_gaia_source_target_and_alcor.csv` | Gaia DR4 `gaiadr4.gaia_source` rows of the source and of Alcor (1565090003967879424), including `tentative_parallax_bias` |
| `02_uhs_dr3_detections.csv` | UKIRT Hemisphere Survey DR3 detections (WFCAM Science Archive): J 2015.05, K 2019.4, H 2023.3 (MKO, aperMag3) |
| `03_ps1_dr2_detections.csv` | Pan-STARRS1 DR2 single-epoch detections (MAST), 2010-2014 |
| `04_photometry_compiled.csv` | compiled photometry with notes on contamination, and absolute magnitudes (derived) |
| `05_proper_motion_without_gaia.csv` | proper motion from ground-based positions only (derived). These fits use no Gaia position or proper motion of the source, but several fix the parallax at the DR4 value; on 2026-12-14 the labels of the two PS1+UHS rows, which said "no Gaia data used", were reworded and that parallax was noted |
| `06_relative_motion_vs_alcor.csv` | proper motion of the source minus Alcor's, and the tangential velocity, for four references for Alcor's motion (DR4, EDR3, Hipparcos-Gaia long-term mean, Hipparcos) (derived) |
| `07_spectral_type_from_published_relations.csv` | spectral type from the Dupuy & Liu 2012 relations (numeric scale: M6 = 6, L0 = 10) (derived). The last row, `F15 Teff(MH)`, is a temperature in K (Filippazzo et al. 2015), not a spectral type. The fits to the Kirkpatrick et al. 2021 census are printed by `review/spt.py` and are not in this file |
| `08_mass_interpolation_bhac15_atmo2020.csv` | mass interpolated in the Baraffe et al. 2015 and ATMO 2020 (Phillips et al. 2020) tables at 0.3-0.625 Gyr from log L, Teff and absolute magnitudes (derived; an earlier calculation with log L -3.73 +- 0.05; the values in the note are from file 15) |
| `09_alcor_glare_mirror_apertures.csv` | residual light of Alcor at the source's separation at other position angles (derived) |
| `10_2mass_rows_near_1999_position.csv` | 2MASS All-Sky PSC row of Alcor and Point Source Reject Table rows within 1.5" of the source's 1999 position (IRSA), with separations (derived columns) |
| `11_vizier_all_catalogue_cone_20as_summary.txt` | summary of an all-catalogue VizieR cone of 20" (CfA mirror), with distances to the source's 1990-2023 track and to Alcor (derived) |
| `12_gaia_dr3_gaia_source_target_and_alcor.csv` | Gaia DR3 `gaiadr3.gaia_source` rows of the source (position only) and of Alcor |
| `13_gaia_dr4_ap_xp_esp_ucd_row.csv` | Gaia DR4 `gaiadr4.ap_xp` row of the source: ESP-UCD temperature, its uncertainty and flag |
| `14_gaia_dr3_parallax_35_47_within_8deg.csv` | Gaia DR3 sources within 8 deg of Alcor with parallax 35-47 mas (37 rows); eleven of them, including Alcor and Mizar A and B, have proper motions within 25 mas/yr of Alcor's long-term motion |
| `15_mass_at_414myr_bhac15_atmo2020.csv` | mass at 300, 391, 414, 437 and 500 Myr for log L/Lsun = -3.83, -3.73 and -3.63 (derived) |
| `16_epoch_astrometry_subset_fits.csv` | refits of the Gaia DR4 epoch astrometry of the source and of two comparison sources (1563591988094487424 and 1563588822704413056): all transits, and subsets by scan direction, distance from a spike line, time and field of view; jackknife errors (derived) |
| `17_epoch_astrometry_shift_terms.csv` | refits of the source with added terms for a shift toward Alcor (derived) |
| `18_epoch_astrometry_transits_alcor_geometry.csv` | per transit: scan angle, offsets of Alcor along and across the scan, distance of the source from the nearer spike line, residual (derived) |
| `19_uhs_comoving_search_limits.csv` | search for further co-moving sources in the UHS images: 5-sigma limits per annulus and band, and the corresponding masses (ATMO 2020; 0.3, 0.414 and 0.5 Gyr) (derived) |
| `20_uhs_comoving_search_objects_examined.csv` | objects examined in that search, around Alcor and Mizar, with the reason each was set aside (derived). Three cells were reworded when this copy was made: the label of the control row, the verdict of row `m801`, and the reason of row `c27`, which now refers to file 21 |
| `21_uhs_ghost_position_test.csv` | position of the compact feature 27" from Alcor, and of the corresponding feature near Mizar, relative to the line from the star to the image reference pixel, per image (derived) |
| `gaia_epoch_astrometry/EPOCH_ASTROMETRY_DR4_<id>.xml` | Gaia DR4 epoch astrometry of the three sources (ESA Gaia Archive DataLink, `RETRIEVAL_TYPE=EPOCH_ASTROMETRY`, `DATA_STRUCTURE=DATAMODEL_GAIA`), as downloaded |
| `22_gaia_dr4_gbms_row.csv` | `gaiadr4.gbms` row of the source (DPAC's bottom-of-the-main-sequence catalogue), read 2026-12-03 16:17 UTC |
| `23_gaia_dr4_gbms_multiples_group.csv` | `gaiadr4.gbms_multiples` rows of group 3794230 (the source with Alcor and the two components of Mizar), read 2026-12-03 16:17 UTC |
| `gaia_epoch_astrometry/gaia_source_ref.csv` | `gaiadr4.gaia_source` rows of the three sources and Alcor, used as the reference for the refits |
| `24_image_epochs_1953_2023.csv` | every image measured for the update of 2026-12-09 (DSS, 2MASS, SDSS, Pan-STARRS1 warps and stacks, UHS, unWISE): survey, band, MJD, detected or not, S/N of both Alcor-subtraction methods, reference stars, offsets from the DR4 track, magnitude or 5-sigma limit (derived; images from IRSA, SDSS, MAST, WSA, NERSC, STScI) |
| `25_image_positions_per_night.csv` | positions per night (bands combined) used in the proper-motion fits, with errors (derived) |
| `26_proper_motion_fits_without_gaia.csv` | proper-motion fits from these positions, without Gaia positions of the source (fixed and free parallax; subsets; rows marked POST HOC were added after the first results), with chi2 against the source's DR4 motion, a fixed source and Alcor's motions (derived) |
| `27_colours_vs_field_early_L.csv` | colours from these images against field L0-L3 dwarfs of Best et al. 2018 (derived) |
| `28_photometry_per_band_variability.csv` | mean magnitude per band and the variability test between epochs (derived) |
| `29_gaia_dr4_all_source_astrometry_within_45as_of_alcor.csv` | Gaia DR4 `gaiadr4.all_source_astrometry` rows within 45" of Alcor (the source, Alcor, and a third entry 18.7" from Alcor that is not in `gaia_source`: quality_flag 5, position only, no parallax or proper motion; possibly an artefact of Alcor's light, not used in the note), retrieved on 2026-12-03 and added to this folder on 2026-12-14; it holds `duplicated_source` for DR4 |
| `image_measurements/` | inputs of the image update: one row per image and survey from the measurement runs (`meas_*.csv`, derived), and the Gaia DR4 (9') and 2MASS PSC (10') reference rows used for the astrometric and photometric solutions (`*_copy.csv`) |

Credit: Gaia DR4 and DR3, ESA/Gaia/DPAC (Gaia Collaboration 2026, doi:10.57780/esa-da4c46f; Gaia Collaboration 2023);
UKIRT Hemisphere Survey (Dye et al. 2018 and later releases; WFCAM Science Archive); Pan-STARRS1 (Chambers et al. 2016;
MAST); 2MASS (Skrutskie et al. 2006; IRSA); SDSS (SDSS DR17); unWISE (Lang 2014; Schlafly et al. 2019; NERSC); Digitized Sky
Survey (STScI); VizieR (CDS). These rows remain under their providers' terms.

Correction of 2026-12-14: the unWISE zero points in `image_measurements/meas_wise.csv` had the wrong sign for the aperture
correction (see `scripts/1565090038328509696/images/drv_wise.py`). The `zp` column of that file was recomputed from the stored
values as 22.5 + corr, where the stored value was 22.5 - corr (the images were not measured again), and data files 24, 27 and
28 were regenerated with `fit_pm.py` and `sed_var_plots.py`. Only the W1 and W2 rows change (magnitudes 0.24 and 0.32 mag
brighter); positions, detections and the other bands are unchanged. The W1 and W2 values remain limited by Alcor's halo.
