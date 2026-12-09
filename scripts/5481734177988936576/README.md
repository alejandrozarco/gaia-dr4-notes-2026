# Scripts for note 11 (TOI-4505)

All scripts take their paths as arguments. Python 3 with numpy, scipy, astropy and matplotlib.

- `duration/`: per-sector duration fits (`c1_fit.py`, `c1_table.py`), pulsation frequencies (`c2_puls.py`), pre-whitening and
  re-fit (`c2_prewhiten_refit.py`, using the fitting chain in `transit_chain.py`), crowding regression (`c2_crowd_reg.py`), ground-based transit fits (`g1_ground_fit.py`).
- `timing/`: transit model and fitting chain (`dtchain.py`), per-transit times (`s1_times.py`), injections (`s1_inject.py`,
  `s4_floor.py`), three-body integration (`s2_nbody.py`), timing-model fits (`s3_fit.py`), shifted outer orbits (`s5_null.py`).

## Run order

Python 3 (numpy, scipy, astropy, matplotlib). `RUN` is the run file of the per-sector duration search for this star (JSON with
`spec` and `real`: ephemeris, template and per-sector fits); `LC` holds the TESS light curves as `150299840_s<sector>.npz`;
`GROUND` holds the ASTEP light curves from ExoFOP. The timing scripts work in a folder `WORK` with `data/F00283.json` (= `RUN`),
`data/lc`, `data/lc_pw`, `raw/exofop_4505` (or set `GROUND_RAW`) and write to `WORK/out`.

1. `duration/c2_puls.py LC RUN TAG OUT`: pulsation frequencies (file 04).
2. `duration/c1_fit.py RUN TAG OUT freeA`: per-sector durations of the original light curves (file 02).
   `duration/c2_prewhiten_refit.py LC RUN TAG WORK/data 12`: pre-whitened light curves (`WORK/data/lc_pw`) and re-fits with
   fixed and free template; `duration/c1_fit.py` on the pre-whitened fixed-template re-fit gives file 03 and figure 1;
   `duration/c1_table.py` prints a re-fit file as a table; `duration/c2_crowd_reg.py` gives the crowding regression.
3. `duration/g1_ground_fit.py RUN GROUND OUT`: ground transits against the TESS trend (file 05, figure 2).
4. `timing/s1_times.py WORK P` and `timing/s1_times.py WORK O noground`: per-transit times, pre-whitened with the ground
   transits and original without them (files 06-07).
5. `timing/s1_inject.py WORK P DPHI` for DPHI 0.20 ... 0.80 (writes `out/inject/`), then `timing/s4_floor.py WORK`: error
   floors (file 08).
6. `timing/s2_nbody.py WORK OUT.npz D0 D1 [NSTEP] [b_ref] [overrides]`: three-body integration for orbit draws D0-D1 (draw 0 =
   DPAC's nominal orbit; 101 draws were used); NSTEP 1200 for the step check, compared
   with `timing/s2_stepcheck.py NB600.npz NB1200.npz` (file 12); a JSON element override for the
   null orbits.
7. `timing/s3_fit.py WORK NPZ...`: timing models (file 09, figures 3-4); with `S3_FLOOR=WORK/out/inject/floors.json`, file 10.
8. `timing/s5_null.py WORK NOMINAL.npz NULL.npz...`: shifted and wrong outer orbits (file 11).

Reproduction (2026-12-09, from a fresh folder with these copies of the scripts): files 02 and 04-12 are reproduced byte for
byte, and file 03 apart from its first (label) line. Files 08-11 were rebuilt from the original injection and three-body
outputs; of these, the injection set at 0.20 was run again and matched byte for byte, and draw 0 of the three-body
integration was run again at both step sizes (file 12 matched; its transit times differ from the original run by at most
0.013 min). The pre-whitened re-fit run again differs from the original at the floating-point level (largest duration
change 0.0001 min). The figure labels were rewritten for this record after the reproduction; the data outputs are unchanged.
