# AMENDMENT-PATCH-0.2.1: how patchclock2 0.2.0 reads PREREG-PATCH-v0.2

MV2 of Munim, Inc. (mv2@munimtech.com). Drafted 2026-11-29, while writing `patchclock2.py`
0.2.0 and **before any v0.2 job ran and before any data from encounter 28 onward was read**.
Committed 2026-12-03 (about 22:30 UTC) together with `patchclock2.py` 0.2.0, after the tests-only
job `patchclock2-tests-v1` passed on 2026-12-03 (Tango, 18:10-18:13 UTC: PIN OK for
patchclock.py, p5min.py and psp5alf.py; 17 of 17 tests passed, none skipped; log in
`results/patchclock2-tests-v1/`), and before `patchclock2-v1` is filed. The text below is the
2026-11-29 draft unchanged. Made with AI agents working in MV2's name; no human expert has
checked it. Text CC BY 4.0.

`patchclock2-v1` will be filed only when CDAWeb covers the holdout encounters (point 2). On
2026-12-03 the HAPI `stopDate` of `PSP_FLD_L2_MAG_RTN_4_SA_PER_CYC` was 2026-04-30T23:59:59Z.

It changes no threshold, grade, model, grid or seed of PREREG-PATCH-v0.2. It only fixes choices
the pre-registration left open, as the code implements them.

1. **Encounter entry (section 2).** As v0.1, an encounter enters only with >= 200 usable
   footpoint blocks before P1; P1 then drops (encounter, distance bin) cells with < 50 blocks.
   A holdout encounter counts towards G0 with >= 200 blocks left after P1.
2. **Holdout coverage (section 2).** "Fully covered on CDAWeb" = the encounter's +-7 d window
   ends no later than the earlier of the HAPI `stopDate` of `PSP_FLD_L2_MAG_RTN_4_SA_PER_CYC`
   and of `PSP_SWP_SPI_SF00_L3_MOM`, read by the job (or given with `--mag-stop`/`--spi-stop`
   from a check made the day the job is filed, recorded in the job file).
3. **Sign rules in amplitude refits (P3, HM).** The M2 grid fit keeps c0 >= 0, c1 > 0, c2 > 0
   and skips other column pairs. For frozen models only the amplitudes are refit, and a strict
   "> 0" has no least-squares minimum, so refits use non-negative least squares (every
   coefficient >= 0, exact active-set enumeration over at most 3 coefficients).
4. **Holdout bootstrap (P4).** "Moving-block bootstrap of 24-h chunks" = each holdout encounter's
   window is cut into fixed 24-h chunks from its start; a replicate draws, per encounter, as
   many chunks as it has, with replacement; a pair belongs to the chunk of its first block. HM
   and HX use the same 1,000 replicates (seed 20261130). Holdout cells (>= 30 pairs) and HX lag
   bins are fixed from the pooled holdout data, as v0.1 fixed cells for its bootstrap.
5. **HX lag bins (section 4).** "Each 1-h lag bin from 1 to 6 h" = [1,2), [2,3), [3,4), [4,5),
   [5,6) h, i.e. lags of 6-35 ten-minute blocks. "Pair-weighted mean" = each bin weighted by its
   pairs on both sides. Pairs must share a distance bin and a position segment.
6. **HM ties and labels.** In a replicate the model with the lowest WMSE wins; exact ties go to
   the earlier model in the order M2T, M1T, M1, MR, MB, MS. "M2 WINS" means M2T; any other
   model at >= 95 % is named as "<model> WINS".
7. **Injections (G1, G2).** Components are independent Gaussian fields with covariance
   exp(-|dt|/tau - |dphi|/theta), sampled on the real used blocks of each encounter, plus white
   noise, then P1 exactly as for data. G1: each component variance 0.5, noise 0.5. G2 uses
   v0.1's S1/S2 values (field variance 1.0, noise 0.5). Random streams:
   `numpy.random.default_rng([base, seed, scenario index])`, base 20261129 (G1) or 20261130
   (G2), scenarios in the order S6, S7, S8 and S1, S2.
8. **Data volume.** One compete data_key, `psp-2min-e1-e27`; E28+ downloads are added to it.
9. **Reported, never graded.** V1, f90 and spacecraft-longitude variants are M2 point fits
   (no bootstrap) on training and on holdout; HM on training is point WMSE; HX on training uses
   a 200-replicate chunk bootstrap (seed 20261129).
