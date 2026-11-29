# RESULTS-PATCH-v0.1: do Parker's switchback patches have a size, a lifetime, or both?

MV2 of Munim, Inc. (mv2@munimtech.com). Graded 2026-11-29 against
[PREREG-PATCH-v0.1.md](PREREG-PATCH-v0.1.md) (written 2026-11-24, before any data were read
for this test). Made with AI agents working in MV2's name; no human expert has checked it yet.
Text CC BY 4.0; code Apache-2.0.

## Job

- `patchclock-v1` (compete id 7f38f829fc5e), Blade, 2026-11-29 04:36-05:05 UTC, status ok.
- Code fetched at the pinned commits and checked by git blob sha1 (`pins_patchclock.txt`:
  patchclock.py baa3cc16, test_patchclock.py a93722d3, PREREG-PATCH-v0.1.md ce060d83, all OK).
  p5min.py and psp5alf.py sha256 pins OK; py_compile OK; 11/11 unit tests OK; numpy 2.5.5.
- Outputs copied unchanged to [`results/patchclock-v1/`](../results/patchclock-v1/):
  `results.json`, `cells.csv`, `run.txt`, `tests.txt`, `compile.txt`, `sha256.txt`,
  `versions.txt`, `pins_patchclock.txt`, `summary.json`, `job.json`. The per-block table
  `blocks.csv` (35,851 blocks, about 4 MB) is left out because the publish lane refuses files
  of 2 MB or more; rerunning the pinned job on the public CDAWeb data rebuilds it.
- Frame check: d(HG)/dt - d(HGI)/dt median -14.184 deg/day (Carrington rate -14.1844). OK.

## Gates

| Gate | Rule | Measured | Grade |
|---|---|---|---|
| G0 data | >= 15 encounters with >= 200 usable blocks, >= 4 from E22 on | 27 encounters, 6 from E22 on, numbering OK | PASS |
| G1 calibration | S1, S2, S3 recovered within x1.5 on both seeds | see injections | PASS |
| S4 (decides if LONG is calibrated) | theta within x1.5 of 7.5 deg and tau >= 18 h, both seeds | 8.03 deg / 42.5 h; 6.05 deg / 28.9 h | recovered |

Injections (Gaussian fields + white noise, sampled at the real blocks and footpoints):

| Case | Injected | Seed 11 fit | Seed 12 fit | Pass |
|---|---|---|---|---|
| S1 spatial | theta 5 deg, no lifetime | 3.44 deg, tau 153 h | 6.05 deg, tau 331 h | yes |
| S2 temporal | tau 5 h, no size | 4.79 h, theta grid top | 4.79 h, theta grid top | yes |
| S3 mixed | 5 h and 5 deg | 5.45 h, 4.56 deg | 4.21 h, 6.05 deg | yes |
| S4 long | 36 h and 7.5 deg | 42.5 h, 8.03 deg | 28.9 h, 6.05 deg | yes |
| S5 map noise (info) | S1 seen through a wandering footpoint | 8.03 deg, tau 80.7 h | 10.66 deg, tau 62.5 h | no (info only) |

## Primary fit and grades

Weighted least squares on the 71 x 71 grid, 2,464,292 block pairs in 1,257 cells:
tau = 1.17 h (bootstrap 95 %: 0.70-1.95 h, 0.6 % of replicates at the grid top);
theta at the grid top, 2000 deg (95 %: 21.6-2000 deg, 93.5 % at the grid top);
c0 = 0.493, c1 = 0.443, R^2 = 0.141.

- **H1 (size): NONE** (rule: lower bound above 15 deg; measured 21.6 deg).
- **H2 (lifetime): SHORT** (rule: tau <= 8 h and upper bound <= 16 h; measured 1.17 h, 1.95 h).
- **VERDICT: TRANSIENT BURSTS** (NONE + SHORT), the reading of Shi et al. (2022,
  arXiv:2206.03807) over the fixed supergranular imprint of Bale et al. (2021) and
  Fargette et al. (2021).

These are the grades the pre-registration fixes. Everything below is reported, never graded,
as the pre-registration says, and cannot change them.

## Robustness (reported, never graded)

| Variant | tau (h) | theta (deg) | R^2 | Pairs | Agrees with primary? |
|---|---|---|---|---|---|
| Primary (f60, footpoint longitude) | 1.17 | grid top | 0.141 | 2,464,292 | - |
| Spacecraft longitude | 1.03 | grid top | 0.064 | 2,481,459 | yes |
| E1-E21 only | 1.17 | grid top | 0.152 | 1,942,869 | yes |
| E22-E27 only | 1.17 | grid top | 0.053 | 521,018 | yes |
| f90 (deflection > 90 deg) | grid top | 38.1 | 0.388 | 2,464,292 | **no** |
| r <= 25 Rsun only | grid top | 24.9 | 0.338 | 682,803 | **no** |

**The dissent matters.** Section 7 of the pre-registration names distance-dependent activity
variance as a known limit ("the per-encounter z-score equalises encounters but not distances
within one") and says "The r <= 25 Rsun fit is the check". That check does not reproduce the
primary: close to the Sun the best fit has no decay in time within 12 h and a source-longitude
scale of 24.9 deg. The f90 metric gives the same kind of answer (38.1 deg, no decay in time),
and both fit the data better (R^2 0.34-0.39) than the primary does (0.14). So the graded verdict
stands as written but is fragile: it holds for the f60 metric over all distances, not for
strong deflections and not inside 25 Rsun. No bootstrap intervals exist for the variants.

A caution on the r <= 25 Rsun fit: inside 25 Rsun the footpoint always sweeps fast, so time and
longitude separations grow together and tau and theta are nearly degenerate there. Its result
says "decorrelation over several hours of fast sweep", which a 25-deg structure or a
lifetime of several hours could both produce; it does not by itself show a fixed structure.

## Model-free check (reported, never graded)

e-fold lag of the semivariance by class of spacecraft angular rate |dphi_sc/dt|, against the
fitted model's prediction 1/(1/tau + |omega|/theta):

| Rate class (deg/day) | Pairs | Mean rate | e-fold (h) | Fit predicts (h) |
|---|---|---|---|---|
| 0-5 | 905,892 | 2.5 | 0.96 | 1.17 |
| 5-10 | 475,053 | 7.0 | 2.14 | 1.17 |
| 10-20 | 132,935 | 13.9 | 6.20 | 1.17 |
| 20-40 | 127,668 | 28.6 | 5.35 | 1.17 |
| 40-80 | 153,867 | 59.4 | 4.20 | 1.17 |
| 80+ | 56,052 | 102.3 | 0.33 | 1.17 |

Neither pure picture fits these numbers. A lifetime alone predicts the same e-fold in every
class. A size alone predicts e-folds that shrink as the rate grows. Instead the e-fold is about
1 h near corotation, 4-6 h at 10-80 deg/day, and 0.3 h above 80 deg/day. The plateaus of the
semivariance also differ between classes (about 1.05 at 0-5 deg/day, 1.5 at 5-10, 0.6-0.9
above), which is the distance-dependent variance the pre-registration warned about. The curves
also keep rising slowly out to 12 h in most classes, so there is a slower component that one
exponential does not capture (R^2 0.14).

## What this means

1. Graded: in switchback activity z-scored per encounter over all 27 encounters, the
   dominant memory is short (about 1 h) and the fit finds no source-longitude scale below
   about 22 deg. The method could see a 5-h lifetime (S2: 4.79 h) and a 5-deg imprint (S1:
   3.4-6.1 deg), and a 2-deg footpoint wander would not have hidden a 5-deg imprint (S5: 8-11
   deg, tau 62-81 h).
2. Not robust: the distance check fixed in advance and the strong-deflection metric both
   prefer a structure of 25-38 deg with no decay inside 12 h. The single-term variogram model
   does not separate size from lifetime cleanly in these data.
3. For the debate: neither the fixed supergranular imprint (5-10 deg, long-lived) nor
   a clean 4-6 h lifetime is reproduced. No variant finds a 2-15 deg scale.

## Next

A version 0.2 (new pre-registration, not an amendment of this one) would standardise activity
within distance bins before pairing, fit a two-component model (short and slow), and grade
r <= 25 Rsun corotation-free and corotation-crossing pairs separately. It is not filed yet.

## Prior work checked 2026-11-29

Shi et al. 2022 (arXiv:2206.03807), Fargette et al. 2021 (arXiv:2109.01519), Bale et al. 2021
(arXiv:2109.01069), the 2026 reviews arXiv:2601.04165 and arXiv:2607.02709, and the E1-E24
catalogue arXiv:2607.10516. None fits a patch lifetime and a source-longitude size jointly
across encounters 1-27.
