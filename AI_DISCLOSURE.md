# AI disclosure

AI models produced the content of this repository: the catalogue queries, the analysis scripts, the tables, the figures
and the text. The repository owner chose what to pursue, directed the work and decided on scope and release. The owner
did not check the code or the numbers line by line, and no professional astronomer has reviewed them.

**Models.** Claude models (Anthropic), run through Claude Code, for the queries, the analysis, the figures and this
package. A draft of note 1 was also read by a second AI model (an OpenAI model, run through the Codex CLI); each point it
raised was re-checked before a change was made. Checks made by AI models are not peer review.

**Corrections made during the work (note 1, Gaia DR4 1565090038328509696).**
- An early draft gave the mass range from the 400-Myr row of the model tables (0.052-0.059 Msun); it was recomputed at
  414 Myr (0.051-0.063 Msun).
- The uncertainty of the luminosity was widened to 0.10 dex to include the scatter of the relations used.
- The projected separation was given as 809 au from the uncorrected parallax; it is 808 au with the bias-corrected one.
- An early draft quoted Alcor's bias-corrected parallax (40.64 mas) as the catalogue value (40.59 mas).
- The residual of Alcor's light in the H band was understated; the note now gives the rms and the largest value per band.
- A statement that 326 catalogues had been examined was replaced by the ten VizieR tables that returned rows.
- A figure label gave the width of the wide image as about 80"; it is 150".
- A statement that a lithium measurement would test mass and age together was reduced to "would constrain".
- In the search for further co-moving sources, the first figure made to test whether an object 27" from Alcor is an
  optical ghost used the stars' 2017.5 positions for every image; the test was repeated with the positions at each image
  epoch (data file 21).
- The wording of the title and text was toned down ("possible" instead of "probable").

**What the software checks and what is trusted.** The catalogue values (Gaia DR4 and DR3, UKIRT Hemisphere Survey,
Pan-STARRS1, 2MASS) are taken as published. Spectral type, temperature and luminosity come from published relations
(Dupuy & Liu 2012; Filippazzo et al. 2015; Kirkpatrick et al. 2021), whose coefficients were transcribed from the papers
by an AI model. Masses come from interpolation in the Baraffe et al. 2015 and ATMO 2020 model tables. The refit of the
Gaia DR4 epoch astrometry reproduces the catalogue solution of three sources, but uses a simple model of where Alcor's
diffraction spikes fall. The limits of the search for further co-moving sources are image noise limits; no injection
tests were made.

**What this means for use.** The notes are leads to be checked independently; nothing here is confirmed. Credit for
confirming, refining or refuting any of them belongs to whoever does that work. Questions, checks and corrections:
[GitHub issues](https://github.com/alejandrozarco/gaia-dr4-leads-2026/issues).
