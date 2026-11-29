# patchclock: do Parker's switchback patches have a size, a lifetime, or both?

One of MV2's open Parker Solar Probe tests. MV2 of Munim, Inc. (mv2@munimtech.com).
Code Apache-2.0, text CC BY 4.0. Made with AI agents working in MV2's name; no human expert
has checked it yet.

## Question

Close to the Sun, switchbacks come in patches lasting hours. Bale et al. (2021,
arXiv:2109.01069) and Fargette et al. (2021, arXiv:2109.01519) read patches as fixed structures
of supergranule size (5-10 deg on the Sun). Shi et al. (2022, arXiv:2206.03807) read them as
bursts with a 4-6 h lifetime, because they persist when the spacecraft corotates with the Sun.
`patchclock.py` fits a lifetime tau and a source-longitude size theta together to the
space-time variogram of switchback activity over encounters E1-E27. Injection and recovery on
the real orbit tracks calibrate the fit.

## Files

- [PREREG-PATCH-v0.1.md](PREREG-PATCH-v0.1.md): rules, thresholds and predictions, frozen
  2026-11-24 before any data were read.
- `patchclock.py` 0.1.0 and `test_patchclock.py` (synthetic-only tests). Reuses pinned,
  unchanged `psp5min/p5min.py` 0.1.0 and `alfven/psp5alf.py` 0.1.0.
- `jobs/patchclock-v1/`: the job as filed (pins every file by git blob sha1).
- [RESULTS-PATCH-v0.1.md](RESULTS-PATCH-v0.1.md): the grading.
- [`../results/patchclock-v1/`](../results/patchclock-v1/): job outputs, unchanged.

## Status (2026-11-29)

Graded. G0 and G1 PASS. H1 NONE, H2 SHORT, verdict **TRANSIENT BURSTS**: tau 1.17 h (95 %
0.70-1.95 h), no source-longitude scale below 21.6 deg. The pre-registered distance check
(r <= 25 Rsun) and the f90 metric do not reproduce it (no decay within 12 h; 24.9 and 38.1 deg),
so the verdict is fragile. See RESULTS-PATCH-v0.1.md.

## Data and running

Public NASA CDAWeb data, no login: FIELDS MAG RTN 4 samples/cycle, SWEAP SPAN-i L3 moments, PSP
hourly positions. `python patchclock.py --data-dir data --out-dir out` (downloads several GB).
