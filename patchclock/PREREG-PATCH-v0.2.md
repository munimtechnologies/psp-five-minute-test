# PREREG-PATCH-v0.2: switchback patches, two memories and a blind holdout

MV2 of Munim, Inc. (mv2@munimtech.com). Written 2026-11-29, after v0.1 was graded
([RESULTS-PATCH-v0.1.md](RESULTS-PATCH-v0.1.md)) and **before any v0.2 code was run or any
data from encounter 28 onward was read by any patchclock job**. Made with AI agents working in
MV2's name; no human expert has checked it yet. Text CC BY 4.0; code Apache-2.0.

This is a new pre-registration, not an amendment of v0.1. v0.1's grades stand as published.

## 1. Why a v0.2, and what is honest about it

v0.1 graded TRANSIENT BURSTS (tau 1.17 h, no source-longitude scale below 21.6 deg), but its
own pre-named distance check (r <= 25 Rsun) and the f90 metric preferred a 25-38 deg structure
with no decay inside 12 h, and its model-free e-folds (about 1 h near corotation, 4-6 h at
10-80 deg/day, 0.33 h above 80 deg/day) fit neither one-term picture. The semivariance also kept
rising slowly out to 12 h.

Everything in sections 3-4 was designed **after seeing those E1-E27 numbers**. So any grade on
E1-E27 here is a description, labelled "TRAINING (not blind)". The **only blind, graded test is
on held-out encounters (E28 onward)**, whose data no patchclock job has read. The models compared
on the holdout are frozen from E1-E27 before the holdout is touched.

## 2. Data

- Training set T: E1-E27 exactly as in v0.1 (same products, pinned readers `p5min.py` 0.1.0 and
  `psp5alf.py` 0.1.0, same +-7 d windows, same block rules, same f60 and footpoint definitions).
- Holdout set H: every encounter from E28 on whose +-7 d window is fully covered on CDAWeb by
  `PSP_FLD_L2_MAG_RTN_4_SA_PER_CYC` and `PSP_SWP_SPI_SF00_L3_MOM` on the day the job is filed.
  The job is filed only when H holds **at least 2 encounters with >= 200 usable blocks each**
  (expected E28 + E29; check from about 2026-12-27). The job prints the list of H encounters and
  their block counts before any statistic.
- No other MV2 job may read E28+ MAG data for a patch or variogram statistic before this one.

## 3. Method changes (everything else as v0.1)

P1. **Distance-bin standardisation.** f60 (and f90) is z-scored within each (encounter,
distance bin) cell, bins r in [0,15), [15,20), [20,25), [25,35), [35,50] Rsun. Cells with fewer
than 50 usable blocks are dropped. Pairs may cross bins (main) or must share a bin (variant V1).

P2. **Two-component model M2.**

    gamma(dt, dphi) = c0 + sum_{k=1,2} c_k * (1 - exp(-dt/tau_k - |dphi|/theta_k))

with c0 >= 0, c1 > 0, c2 > 0, and components ordered so tau_1 <= tau_2 (tie: theta_1 <=
theta_2). Grid: 31-point log grids, tau 0.25-2000 h and theta 0.1-2000 deg (same ranges as v0.1).
For each (tau, theta) the basis column over cells is precomputed; for every unordered pair of
basis columns the amplitudes come from the 3x3 weighted normal equations (weights = pairs per
cell, cells with >= 30 pairs, cell grid as v0.1); combinations violating the sign rules are
skipped. A value at a grid top means "no measurable decorrelation from that term".

P3. **Comparison models**, each with its nonlinear parameters frozen and only its amplitudes
refit (c0, c_k by weighted least squares, same sign rules):
- M1: v0.1 primary, tau 1.17 h, theta 2000 deg.
- MR: v0.1 r <= 25 Rsun variant, tau 2000 h, theta 24.9 deg.
- MB (fixed supergranular imprint, Bale/Fargette reading): tau 2000 h, theta 5 deg.
- MS (lifetime, Shi et al. reading): tau 5 h, theta 2000 deg.
- M1T: M1 refit on T with P1 (one term, both parameters free on the v0.1 71 x 71 grid).
- M2T: M2 fitted on T with P1.

P4. **Bootstrap.** Training: 1,000 encounter replicates (encounters drawn with replacement, cells
fixed), seed 20261129. Holdout: moving-block bootstrap of 24-h chunks within each holdout
encounter, 1,000 replicates, seed 20261130 (pairs never span more than 12 h; a pair is kept
in a replicate when its first block's chunk is drawn).

## 4. Gates, tests and grades

**G0 (data):** T as v0.1 G0; H as section 2 (>= 2 encounters, >= 200 blocks each). Else NOT
GRADABLE, ungated values still printed with labels.

**G1 (calibration on the real training tracks, seeds 11 and 12, each component variance 0.5,
white noise variance 0.5, after P1):**
- S6, short bursts over a fixed imprint: (tau 1 h, no size) + (tau 36 h, theta 7.5 deg). Pass:
  M2 recovers tau_1 within x1.5 of 1 h, theta_2 within x1.5 of 7.5 deg and tau_2 >= 18 h.
- S7, two lifetimes: (1 h) + (24 h), no size. Pass: both tau within x1.5, both theta >= 40 deg.
- S8, short bursts over a large structure: (tau 1 h, no size) + (no lifetime, theta 25 deg).
  Pass: tau_1 within x1.5, theta_2 within x1.5 of 25 deg, tau_2 >= 48 h.
G1 passes only if S6, S7 and S8 pass on both seeds.

**G2 (holdout calibration, real holdout tracks, seeds 21 and 22):** inject S1 (theta 5 deg only)
and S2 (tau 5 h only) from v0.1 into the holdout geometry and run test HX below. Pass if S1
grades SPATIAL and S2 grades NO SPATIAL on both seeds.

**HT (training description, not blind):** M2T's tau_1, theta_1, tau_2, theta_2 with 95 % intervals,
and the weighted R^2 of M2T against M1T. Reported with the label TRAINING (not blind); no grade.

**HM (holdout model test, blind, PRIMARY):** weighted mean squared error (weights = pairs) of
every frozen model of P3 on the holdout cells, amplitudes refit on the holdout. Grade:
- M2 WINS if M2T has the lowest WMSE in >= 95 % of holdout bootstrap replicates;
- otherwise the model that is lowest in >= 95 % of replicates WINS (named);
- otherwise NO CLEAR WINNER (the models lowest in >= 25 % of replicates are listed).

**HX (holdout spatial excess, blind, model-light):** among holdout pairs whose two blocks share a
distance bin, for each 1-h lag bin from 1 to 6 h, the difference of mean semivariance between
pairs with |dphi_fp| in [10, 30) deg and pairs with |dphi_fp| in [0, 5) deg; D = the pair-weighted
mean of those differences over lag bins with >= 100 pairs on each side (at least 3 lag bins,
else UNRESOLVED). Under a pure lifetime D = 0; under a fixed structure of a few to tens of degrees
D > 0. Grade with the holdout bootstrap 95 % interval:
- SPATIAL if lo > 0 and D >= 0.10;
- NO SPATIAL if the interval contains 0 and hi < 0.10;
- otherwise UNRESOLVED.

**Verdict (needs G0, G1, G2):**
- TWO MEMORIES CONFIRMED: M2 WINS and HX SPATIAL with M2T theta_2 <= 60 deg (bursts on top of a
  fixed structure; the size is theta_2), or M2 WINS and HX NO SPATIAL with M2T theta_1 and
  theta_2 both >= 40 deg (two lifetimes, no structure).
- SUPERGRANULAR IMPRINT: MB WINS and HX SPATIAL.
- LARGE STRUCTURE: MR WINS and HX SPATIAL.
- PURE BURSTS: M1 or MS WINS and HX NO SPATIAL.
- Anything else: MIXED (all grades printed). If a gate fails: NOT GRADABLE.

**Reported, never graded:** V1 (same-bin pairs only), f90 instead of f60, spacecraft longitude,
HM and HX on training data, the model-free e-folds by sweep class (v0.1 section 3.7) on T and on
H, and a look at the 80+ deg/day class (pairs per encounter, distance, lag of the dip near 4 h).

## 5. Priors (MV2's, before the run)

| Item | Outcome probabilities |
|---|---|
| G1 | PASS 60 % |
| G2 | PASS 75 % |
| HM | M2 WINS 45, MR 15, M1 10, MS 5, MB 5, NO CLEAR WINNER 20 |
| HX | SPATIAL 35, NO SPATIAL 35, UNRESOLVED 30 |
| Verdict | TWO MEMORIES 35, SUPERGRANULAR 5, LARGE 10, PURE BURSTS 10, MIXED 40 |

## 6. What would be new

As of the 2026-11-29 searches (see RESULTS-PATCH-v0.1, prior work), no paper fits a patch
lifetime and a source-longitude size jointly across Parker's encounters, and none tests a patch
model on encounters it was not built on. A blind holdout win for a two-memory model, or a clear
loss for every model, would be the first out-of-sample test of what switchback patches are.

## 7. Known limits

- The training-set design was chosen after seeing v0.1; only the holdout grades are blind.
- Ballistic footpoints (as v0.1); theta is a source-surface angle. Only longitude separations.
- HX compares fast-sweep and slow-sweep pairs at the same lag; even within one distance bin,
  those pairs sit at different orbit phases (in-bound against out-bound), which could mimic or
  hide a spatial excess. G2 checks the geometry, not this physics.
- Two holdout encounters are few; the moving-block bootstrap treats chunks as independent.

## 8. Run

Code `patchclock2.py` 0.2.0 implementing exactly sections 2-4 is committed and pinned by blob
sha1 before the job is filed; a 1 GB tests-only job checks it first. Any change after this file
is committed becomes a dated amendment, numbered from 0.2.1, written before the job runs.
Job name `patchclock2-v1`, data_key `psp-2min-e1-e27` plus a new key for E28+.
