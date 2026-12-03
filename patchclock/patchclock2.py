#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. Written by AI agents working for MV2 of Munim, Inc.
"""patchclock2 0.2.0 - switchback patches: two memories and a blind holdout.

Implements patchclock/PREREG-PATCH-v0.2.md (frozen 2026-11-29) sections 2-4.
Everything not changed there is v0.1 and is reused unchanged from the pinned
patchclock.py 0.1.0 (blob baa3cc16), p5min.py 0.1.0 and psp5alf.py 0.1.0:
block activity f60/f90, ballistic footpoints, positions, encounter binning.

New in 0.2.0:
  P1  activity z-scored within (encounter, distance bin) cells,
      bins r in [0,15) [15,20) [20,25) [25,35) [35,50] Rsun, cells < 50 blocks dropped;
  P2  two-component variogram M2 on 31-point log grids (tau 0.25-2000 h,
      theta 0.1-2000 deg); amplitudes from the weighted normal equations,
      solved for every unordered pair of basis columns via one centred Gram matrix;
  P3  frozen rival models (M1, MR, MB, MS, M1T, M2T), amplitudes refit only;
  P4  training: encounter bootstrap (seed 20261129); holdout: bootstrap of
      24-h chunks within each holdout encounter (seed 20261130);
  G0-G2, HT, HM (primary, blind), HX (blind), verdict; reported-only variants.

Holdout H = encounters from E28 on whose +-7 d window ends before the CDAWeb
stop dates of the magnetometer and SPAN-i datasets (read from HAPI /info, or
given by --mag-stop / --spi-stop), with >= 200 usable blocks each. The list of
H encounters and their block counts is printed before any statistic.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
import time
import urllib.parse

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (os.path.join(os.path.dirname(_HERE), "psp5min"),
           os.path.join(os.path.dirname(_HERE), "alfven"), _HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)
import patchclock as PC  # noqa: E402  (pinned v0.1 code, unchanged)

P = PC.P

VERSION = "0.2.0"
R_EDGES = (0.0, 15.0, 20.0, 25.0, 35.0, 50.0)
NRB = len(R_EDGES) - 1
RBIN_MIN = 50                     # blocks per (encounter, distance bin) cell
ENC_MIN = PC.MIN_ENC_BLOCKS       # 200, as v0.1
TAU2 = np.logspace(math.log10(0.25), math.log10(2000.0), 31)     # h
THETA2 = np.logspace(math.log10(0.1), math.log10(2000.0), 31)    # deg
CELL_MIN = PC.CELL_MIN_N          # 30 pairs per (lag, |dphi|) cell
DET_REL = 1e-10
N_BOOT = 1000
SEED_T = 20261129
SEED_H = 20261130
CHUNK_S = 86400.0
H_FIRST_ENC = 28
H_MIN_ENC = 2
TRAIN_LAST_ENC = 27
FROZEN = (("M1", ((1.17, 2000.0),)), ("MR", ((2000.0, 24.9),)),
          ("MB", ((2000.0, 5.0),)), ("MS", ((5.0, 2000.0),)))
MODEL_ORDER = ("M2T", "M1T", "M1", "MR", "MB", "MS")
# HX: 1-h lag bins [1,2) .. [5,6) h = lags of 6..35 ten-minute blocks
HX_NBIN = 5
HX_NEAR = (0.0, 5.0)
HX_FAR = (10.0, 30.0)
HX_MIN_PAIRS = 100
HX_MIN_BINS = 3
HX_D_MIN = 0.10
INF = math.inf
G1_SCEN = (("S6", ((1.0, INF), (36.0, 7.5))),
           ("S7", ((1.0, INF), (24.0, INF))),
           ("S8", ((1.0, INF), (INF, 25.0))))
G1_SEEDS = (11, 12)
G1_COMP_VAR = 0.5
G1_NUGGET = 0.5
G2_SCEN = (("S1", ((INF, 5.0),)), ("S2", ((5.0, INF),)))
G2_SEEDS = (21, 22)
G2_COMP_VAR = 1.0
G2_NUGGET = PC.INJ_NUGGET         # 0.5, as v0.1
MAG_HAPI_ID = "PSP_FLD_L2_MAG_RTN_4_SA_PER_CYC"
SPI_HAPI_ID = "PSP_SWP_SPI_SF00_L3_MOM"


# ------------------------------------------------------------- P1
def rbin_of(r_rs):
    """Distance-bin index 0..4, -1 outside [0, 50] Rsun or non-finite."""
    r = np.asarray(r_rs, float)
    rr = np.where(np.isfinite(r), r, -1.0)
    b = np.searchsorted(np.asarray(R_EDGES), rr, side="right") - 1
    b = np.where(rr == R_EDGES[-1], NRB - 1, b)
    bad = (~np.isfinite(r)) | (rr < R_EDGES[0]) | (rr > R_EDGES[-1])
    return np.where(bad, -1, b).astype(np.int64)


def zscore_bins(a, ok, r_rs, min_n=RBIN_MIN, enc_min=ENC_MIN):
    """P1: z-score within each distance bin of one encounter. The encounter
    needs >= enc_min usable blocks (v0.1 rule); a bin needs >= min_n."""
    a = np.asarray(a, float)
    ok = np.asarray(ok, bool) & np.isfinite(a)
    rb = rbin_of(r_rs)
    z = np.full(len(a), np.nan)
    used = np.zeros(len(a), bool)
    if ok.sum() < enc_min:
        return z, used, rb
    for b in range(NRB):
        m = ok & (rb == b)
        if m.sum() < min_n:
            continue
        v = a[m]
        sd = float(v.std())
        if not sd > 0:
            continue
        z[m] = (v - v.mean()) / sd
        used[m] = True
    return z, used, rb


def chunk_of(tc, g0):
    return np.floor((np.asarray(tc, float) - float(g0)) / CHUNK_S).astype(np.int64)


# ------------------------------------------------------------- pair sums
def pair_sums(z, phi, seg, used, rb, same_bin=False, chunk=None, nchunk=1):
    """(nchunk, 4, NLAG, NPHI): count, sum 0.5 (z_i - z_j)^2, sum dt (h), sum
    |dphi| (deg), by the chunk of the pair's FIRST block."""
    z = np.asarray(z, float)
    phi = np.asarray(phi, float)
    seg = np.asarray(seg)
    rb = np.asarray(rb)
    n = len(z)
    ok = np.asarray(used, bool) & np.isfinite(z) & np.isfinite(phi)
    ch = np.zeros(n, np.int64) if chunk is None else np.asarray(chunk, np.int64)
    out = np.zeros((nchunk, 4, PC.NLAG, PC.NPHI))
    for k in range(1, PC.NLAG + 1):
        if k >= n:
            break
        a, b = slice(0, n - k), slice(k, n)
        m = ok[a] & ok[b] & (seg[a] == seg[b])
        if same_bin:
            m &= rb[a] == rb[b]
        if not m.any():
            continue
        g = 0.5 * (z[a][m] - z[b][m]) ** 2
        dp = np.abs(phi[b][m] - phi[a][m])
        j = np.clip(np.searchsorted(PC.DPHI_EDGES, dp, side="right") - 1, 0, PC.NPHI - 1)
        idx = ch[a][m] * PC.NPHI + j
        size = nchunk * PC.NPHI
        cnt = np.bincount(idx, minlength=size)[:size].reshape(nchunk, PC.NPHI).astype(float)
        out[:, 0, k - 1] += cnt
        out[:, 1, k - 1] += np.bincount(idx, weights=g, minlength=size)[:size].reshape(nchunk, PC.NPHI)
        out[:, 2, k - 1] += cnt * (k * PC.BLOCK_S / 3600.0)
        out[:, 3, k - 1] += np.bincount(idx, weights=dp, minlength=size)[:size].reshape(nchunk, PC.NPHI)
    return out


def hx_bin_of_lag(k):
    """HX lag bin of a lag of k ten-minute blocks: [1,2) h -> 0 ... [5,6) h -> 4."""
    b = k // 6 - 1
    return b if 0 <= b < HX_NBIN else -1


def hx_sums(z, phi, seg, used, rb, chunk=None, nchunk=1):
    """(nchunk, 2 groups near/far, 2 count/sum gamma, HX_NBIN), same-bin pairs only."""
    z = np.asarray(z, float)
    phi = np.asarray(phi, float)
    seg = np.asarray(seg)
    rb = np.asarray(rb)
    n = len(z)
    ok = np.asarray(used, bool) & np.isfinite(z) & np.isfinite(phi)
    ch = np.zeros(n, np.int64) if chunk is None else np.asarray(chunk, np.int64)
    out = np.zeros((nchunk, 2, 2, HX_NBIN))
    for k in range(1, PC.NLAG + 1):
        hb = hx_bin_of_lag(k)
        if hb < 0 or k >= n:
            continue
        a, b = slice(0, n - k), slice(k, n)
        m = ok[a] & ok[b] & (seg[a] == seg[b]) & (rb[a] == rb[b])
        if not m.any():
            continue
        g = 0.5 * (z[a][m] - z[b][m]) ** 2
        dp = np.abs(phi[b][m] - phi[a][m])
        c = ch[a][m]
        for grp, (lo, hi) in enumerate((HX_NEAR, HX_FAR)):
            s = (dp >= lo) & (dp < hi)
            out[:, grp, 0, hb] += np.bincount(c[s], minlength=nchunk)[:nchunk]
            out[:, grp, 1, hb] += np.bincount(c[s], weights=g[s], minlength=nchunk)[:nchunk]
    return out


def hx_valid_bins(H):
    """Lag bins with >= HX_MIN_PAIRS pairs on each side (H shape (2, 2, HX_NBIN))."""
    return (H[0, 0] >= HX_MIN_PAIRS) & (H[1, 0] >= HX_MIN_PAIRS)


def hx_stat(H, bins=None):
    """D = pair-weighted mean over lag bins of mean gamma(far) - mean gamma(near);
    weight of a bin = its pairs on both sides. nan if fewer than HX_MIN_BINS bins."""
    H = np.asarray(H, float)
    if bins is None:
        bins = hx_valid_bins(H)
    bins = np.asarray(bins, bool) & (H[0, 0] > 0) & (H[1, 0] > 0)
    if bins.sum() < HX_MIN_BINS:
        return float("nan")
    nn, nf = H[0, 0][bins], H[1, 0][bins]
    diff = H[1, 1][bins] / nf - H[0, 1][bins] / nn
    w = nn + nf
    return float((w * diff).sum() / w.sum())


def grade_hx(D, ci):
    if not (math.isfinite(D) and ci and len(ci) == 2 and all(math.isfinite(x) for x in ci)):
        return "UNRESOLVED"
    lo, hi = ci
    if lo > 0 and D >= HX_D_MIN:
        return "SPATIAL"
    if lo <= 0.0 <= hi and hi < HX_D_MIN:
        return "NO SPATIAL"
    return "UNRESOLVED"


# ------------------------------------------------------------- P2: M2 fit
def basis(dt, dp, taus, thetas):
    tg, thg = np.meshgrid(np.asarray(taus, float), np.asarray(thetas, float), indexing="ij")
    tg, thg = tg.ravel(), thg.ravel()
    X = 1.0 - np.exp(-(np.asarray(dt)[None, :] / tg[:, None] + np.asarray(dp)[None, :] / thg[:, None]))
    return X, tg, thg


def cells_of(S, cell_min=CELL_MIN):
    """Fixed cells (pairs >= cell_min) of pooled sums S (4, NLAG, NPHI)."""
    n = S[0].ravel()
    keep = n >= cell_min
    dt = S[2].ravel()[keep] / n[keep]
    dp = S[3].ravel()[keep] / n[keep]
    return keep, dt, dp


def design2(S, cell_min=CELL_MIN):
    keep, dt, dp = cells_of(S, cell_min)
    X, tg, thg = basis(dt, dp, TAU2, THETA2)
    iu, ju = np.triu_indices(X.shape[0], k=1)
    return {"keep": keep, "X": X, "tau": tg, "theta": thg, "dt": dt, "dp": dp,
            "ncell": int(keep.sum()), "iu": iu, "ju": ju}


def fit_m2(D, n, gsum):
    """Best unordered pair of grid columns for c0 + c1 X_i + c2 X_j by weighted
    least squares with c0 >= 0, c1 > 0, c2 > 0; components ordered tau_1 <= tau_2
    (tie: theta_1 <= theta_2)."""
    w = np.asarray(n, float)
    W = float(w.sum())
    if W <= 0 or D["ncell"] < 10:
        return None
    y = np.where(w > 0, np.asarray(gsum, float) / np.maximum(w, 1e-300), 0.0)
    X = D["X"]
    Xw = X * w[None, :]
    Sx = Xw.sum(axis=1)
    G = Xw @ X.T - np.outer(Sx, Sx) / W
    swy = float((w * y).sum())
    bv = Xw @ y - Sx * swy / W
    syy = float((w * y * y).sum() - swy ** 2 / W)
    i, j = D["iu"], D["ju"]
    d = np.diag(G)
    a11, a22, a12 = d[i], d[j], G[i, j]
    b1, b2 = bv[i], bv[j]
    det = a11 * a22 - a12 * a12
    with np.errstate(invalid="ignore", divide="ignore"):
        okd = det > DET_REL * np.abs(a11 * a22)
        c1 = (a22 * b1 - a12 * b2) / det
        c2 = (a11 * b2 - a12 * b1) / det
        c0 = (swy - c1 * Sx[i] - c2 * Sx[j]) / W
        red = c1 * b1 + c2 * b2
    valid = okd & (c1 > 0) & (c2 > 0) & (c0 >= 0) & np.isfinite(red)
    if not valid.any():
        return None
    score = np.where(valid, red, -np.inf)
    p = int(np.argmax(score))
    ii, jj = int(i[p]), int(j[p])
    comps = [(float(D["tau"][ii]), float(D["theta"][ii]), float(c1[p])),
             (float(D["tau"][jj]), float(D["theta"][jj]), float(c2[p]))]
    comps.sort(key=lambda c: (c[0], c[1]))
    top_t, top_th = float(TAU2[-1]), float(THETA2[-1])
    return {"tau1_h": comps[0][0], "theta1_deg": comps[0][1], "c1": comps[0][2],
            "tau2_h": comps[1][0], "theta2_deg": comps[1][1], "c2": comps[1][2],
            "c0": float(c0[p]), "r2": float(score[p] / syy) if syy > 0 else float("nan"),
            "tau1_at_grid_max": int(comps[0][0] >= top_t * 0.999),
            "theta1_at_grid_max": int(comps[0][1] >= top_th * 0.999),
            "tau2_at_grid_max": int(comps[1][0] >= top_t * 0.999),
            "theta2_at_grid_max": int(comps[1][1] >= top_th * 0.999),
            "pairs": W, "cells": D["ncell"]}


def fit2_cells(S):
    D = design2(S)
    return fit_m2(D, S[0].ravel()[D["keep"]], S[1].ravel()[D["keep"]]), D


def boot_m2(cells_list, D, n_boot=N_BOOT, seed=SEED_T):
    """Encounter bootstrap of the M2 parameters, cells fixed."""
    keep = D["keep"]
    Ns = np.array([c[0].ravel()[keep] for c in cells_list])
    Gs = np.array([c[1].ravel()[keep] for c in cells_list])
    nE = len(cells_list)
    rng = np.random.default_rng(seed)
    keys = ("tau1_h", "theta1_deg", "tau2_h", "theta2_deg")
    vals = {k: [] for k in keys}
    for _ in range(n_boot):
        cnt = np.bincount(rng.integers(0, nE, nE), minlength=nE).astype(float)
        f = fit_m2(D, cnt @ Ns, cnt @ Gs)
        if f:
            for k in keys:
                vals[k].append(f[k])
    out = {"n_ok": len(vals["tau1_h"])}
    if out["n_ok"] < 0.5 * n_boot:
        return out
    for k in keys:
        lv = np.log(np.asarray(vals[k]))
        out[k + "_95"] = [float(np.exp(np.percentile(lv, 2.5))), float(np.exp(np.percentile(lv, 97.5)))]
        top = TAU2[-1] if k.startswith("tau") else THETA2[-1]
        out[k + "_frac_at_grid_max"] = float(np.mean(np.asarray(vals[k]) >= top * 0.999))
    return out


# ------------------------------------------------------------- P3: frozen models
def nnls_small(A, w, y):
    """Weighted least squares of y on the columns of A with every coefficient
    >= 0, by enumerating active sets (A has at most 3 columns). Returns (sse, coef)."""
    A = np.asarray(A, float)
    w = np.asarray(w, float)
    y = np.asarray(y, float)
    sw = np.sqrt(np.maximum(w, 0.0))
    k = A.shape[1]
    best_sse = float((w * y * y).sum())
    best = np.zeros(k)
    for mask in range(1, 1 << k):
        cols = [c for c in range(k) if mask >> c & 1]
        As = A[:, cols] * sw[:, None]
        c, *_ = np.linalg.lstsq(As, y * sw, rcond=None)
        if np.any(c < 0):
            continue
        r = y - A[:, cols] @ c
        sse = float((w * r * r).sum())
        if sse < best_sse - 1e-15:
            best_sse = sse
            best = np.zeros(k)
            best[cols] = c
    return best_sse, best


def model_matrix(params, dt, dp):
    """Columns [1, X_1, (X_2)] for frozen (tau, theta) components on cells (dt, dp)."""
    cols = [np.ones(len(dt))]
    for tau, th in params:
        cols.append(1.0 - np.exp(-(np.asarray(dt) / tau + np.asarray(dp) / th)))
    return np.stack(cols, axis=1)


def frozen_models(m1t, m2t):
    out = [(name, prm) for name, prm in FROZEN]
    if m1t:
        out.append(("M1T", ((m1t["tau_h"], m1t["theta_deg"]),)))
    if m2t:
        out.append(("M2T", ((m2t["tau1_h"], m2t["theta1_deg"]), (m2t["tau2_h"], m2t["theta2_deg"]))))
    order = {k: i for i, k in enumerate(MODEL_ORDER)}
    out.sort(key=lambda x: order[x[0]])
    return out


def wmse_all(models, dt, dp, n, gsum):
    w = np.asarray(n, float)
    W = float(w.sum())
    y = np.where(w > 0, np.asarray(gsum, float) / np.maximum(w, 1e-300), 0.0)
    res = {}
    for name, prm in models:
        sse, coef = nnls_small(model_matrix(prm, dt, dp), w, y)
        res[name] = {"wmse": sse / W if W > 0 else float("nan"), "coef": [float(c) for c in coef]}
    return res


def grade_hm(frac):
    if frac.get("M2T", 0.0) >= 0.95:
        return "M2 WINS", []
    for name in MODEL_ORDER:
        if frac.get(name, 0.0) >= 0.95:
            return f"{name} WINS", []
    return "NO CLEAR WINNER", [k for k in MODEL_ORDER if frac.get(k, 0.0) >= 0.25]


# ------------------------------------------------------------- P4: chunk bootstrap
def chunk_draws(nchunks, n_boot=N_BOOT, seed=SEED_H):
    """Per replicate, per holdout encounter, how often each of its 24-h chunks is drawn."""
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n_boot):
        out.append([np.bincount(rng.integers(0, m, m), minlength=m).astype(float) if m > 0
                    else np.zeros(0) for m in nchunks])
    return out


def replicate_sum(arrs, counts):
    """Sum over encounters of counts_e @ arrs_e (arrs_e shape (nchunk_e, ...))."""
    tot = None
    for a, c in zip(arrs, counts):
        if a.shape[0] == 0:
            continue
        s = np.tensordot(c, a, axes=(0, 0))
        tot = s if tot is None else tot + s
    return tot


def holdout_hm(models, Hcells, draws):
    """HM on the holdout: cells fixed from the pooled holdout sums; WMSE of every
    model on the full holdout and the share of replicates in which each is lowest."""
    S = sum(a.sum(axis=0) for a in Hcells)
    keep, dt, dp = cells_of(S)
    full = wmse_all(models, dt, dp, S[0].ravel()[keep], S[1].ravel()[keep])
    wins = {name: 0 for name, _ in models}
    nrep = 0
    for cnts in draws:
        R = replicate_sum(Hcells, cnts)
        if R is None:
            continue
        r = wmse_all(models, dt, dp, R[0].ravel()[keep], R[1].ravel()[keep])
        vals = [(r[name]["wmse"], MODEL_ORDER.index(name), name) for name, _ in models
                if math.isfinite(r[name]["wmse"])]
        if not vals:
            continue
        wins[min(vals)[2]] += 1
        nrep += 1
    frac = {k: (v / nrep if nrep else 0.0) for k, v in wins.items()}
    grade, listed = grade_hm(frac) if nrep else ("NOT GRADABLE", [])
    return {"cells": int(keep.sum()), "pairs": float(S[0].sum()), "full": full,
            "win_frac": frac, "replicates": nrep, "grade": grade, "listed": listed}


def holdout_hx(Hhx, draws):
    """HX with the lag bins fixed from the pooled data, 95 % chunk-bootstrap interval."""
    Hs = sum(a.sum(axis=0) for a in Hhx)
    bins = hx_valid_bins(Hs)
    D = hx_stat(Hs, bins)
    reps = []
    if math.isfinite(D):
        for cnts in draws:
            R = replicate_sum(Hhx, cnts)
            if R is None:
                continue
            v = hx_stat(R, bins)
            if math.isfinite(v):
                reps.append(v)
    ci = [float(np.percentile(reps, 2.5)), float(np.percentile(reps, 97.5))] if len(reps) >= 0.5 * len(draws) and reps else None
    per_bin = []
    for b in range(HX_NBIN):
        nn, nf = Hs[0, 0, b], Hs[1, 0, b]
        per_bin.append({"lag_h": [b + 1, b + 2], "pairs_near": int(nn), "pairs_far": int(nf),
                        "gamma_near": float(Hs[0, 1, b] / nn) if nn > 0 else None,
                        "gamma_far": float(Hs[1, 1, b] / nf) if nf > 0 else None,
                        "used": bool(bins[b])})
    return {"D": D, "ci95": ci, "replicates": len(reps), "bins_used": int(bins.sum()),
            "per_bin": per_bin, "grade": grade_hx(D, ci)}


# ------------------------------------------------------------- injections
def gauss_field(t_h, phi, tau_h, theta_deg, rng):
    """Unit-variance Gaussian field with covariance exp(-|dt|/tau - |dphi|/theta)."""
    t_h = np.asarray(t_h, float)
    phi = np.asarray(phi, float)
    m = len(t_h)
    r = np.zeros((m, m))
    if math.isfinite(tau_h):
        r += np.abs(t_h[:, None] - t_h[None, :]) / tau_h
    if math.isfinite(theta_deg):
        r += np.abs(phi[:, None] - phi[None, :]) / theta_deg
    C = np.exp(-r)
    del r
    C[np.diag_indices(m)] += 1e-6
    try:
        L = np.linalg.cholesky(C)
        return L @ rng.standard_normal(m)
    except np.linalg.LinAlgError:
        w, V = np.linalg.eigh(C)
        return V @ (np.sqrt(np.clip(w, 0.0, None)) * rng.standard_normal(m))


def inject(e, comps, comp_var, nugget, rng):
    """Synthetic activity on encounter e's used blocks (its real track),
    then P1 exactly as for the data. Returns (z, used, rb)."""
    ok = e["used"]
    a = np.full(len(ok), np.nan)
    idx = np.flatnonzero(ok)
    if len(idx) == 0:
        return np.full(len(ok), np.nan), np.zeros(len(ok), bool), e["rb"]
    th = e["tc"][idx] / 3600.0
    ph = e["phi_fp"][idx]
    x = math.sqrt(nugget) * rng.standard_normal(len(idx))
    for tau, theta in comps:
        x = x + math.sqrt(comp_var) * gauss_field(th, ph, tau, theta, rng)
    a[idx] = x
    return zscore_bins(a, ok, e["r_rs"], enc_min=0)


def within(x, ref, fac=1.5):
    return bool(x is not None and math.isfinite(x) and ref / fac <= x <= ref * fac)


def g1_pass(name, f):
    if not f:
        return False
    t1, th1, t2, th2 = f["tau1_h"], f["theta1_deg"], f["tau2_h"], f["theta2_deg"]
    if name == "S6":
        return within(t1, 1.0) and within(th2, 7.5) and t2 >= 18.0
    if name == "S7":
        return within(t1, 1.0) and within(t2, 24.0) and th1 >= 40.0 and th2 >= 40.0
    if name == "S8":
        return within(t1, 1.0) and within(th2, 25.0) and t2 >= 48.0
    return False


def run_g1(T, D, log):
    out = {}
    for si, (name, comps) in enumerate(G1_SCEN):
        out[name] = []
        for sd in G1_SEEDS:
            rng = np.random.default_rng([SEED_T, sd, si])
            tot = np.zeros((4, PC.NLAG, PC.NPHI))
            for e in T:
                z, used, rb = inject(e, comps, G1_COMP_VAR, G1_NUGGET, rng)
                tot += pair_sums(z, e["phi_fp"], e["seg"], used, rb)[0]
            f = fit_m2(D, tot[0].ravel()[D["keep"]], tot[1].ravel()[D["keep"]])
            rec = {"seed": sd, "fit": f, "pass": g1_pass(name, f)}
            out[name].append(rec)
            log(f"PCLK2_G1: {name} seed={sd} " + json.dumps(rec, default=jd))
    grade = "PASS" if all(all(r["pass"] for r in out[n]) for n, _ in G1_SCEN) else "FAIL"
    return grade, out


def run_g2(H, draws, log):
    out = {}
    for si, (name, comps) in enumerate(G2_SCEN):
        out[name] = []
        for sd in G2_SEEDS:
            rng = np.random.default_rng([SEED_H, sd, si])
            arrs = []
            for e in H:
                z, used, rb = inject(e, comps, G2_COMP_VAR, G2_NUGGET, rng)
                arrs.append(hx_sums(z, e["phi_fp"], e["seg"], used, rb, e["chunk"], e["nchunk"]))
            hx = holdout_hx(arrs, draws)
            want = "SPATIAL" if name == "S1" else "NO SPATIAL"
            rec = {"seed": sd, "D": hx["D"], "ci95": hx["ci95"], "grade": hx["grade"],
                   "pass": hx["grade"] == want}
            out[name].append(rec)
            log(f"PCLK2_G2: {name} seed={sd} " + json.dumps(rec, default=jd))
    grade = "PASS" if all(all(r["pass"] for r in out[n]) for n, _ in G2_SCEN) else "FAIL"
    return grade, out


# ------------------------------------------------------------- grades
def grade_g0(T_info, H_info):
    t_good = [e for e in T_info if e.get("used", 0) >= ENC_MIN]
    t_new = sum(1 for e in t_good if e["enc"] >= PC.NEW_FIRST_ENC)
    t_ok = len(t_good) >= 15 and t_new >= 4
    h_good = [e for e in H_info if e.get("used", 0) >= ENC_MIN]
    h_ok = len(h_good) >= H_MIN_ENC
    return ("PASS" if (t_ok and h_ok) else "FAIL"), {
        "train_encounters": len(t_good), "train_E22plus": t_new, "train_ok": t_ok,
        "holdout_encounters": len(h_good), "holdout_ok": h_ok}


def verdict2(g0, g1, g2, hm, hx, m2t):
    if g0 != "PASS" or g1 != "PASS" or g2 != "PASS":
        return "NOT GRADABLE"
    th1 = m2t["theta1_deg"] if m2t else float("nan")
    th2 = m2t["theta2_deg"] if m2t else float("nan")
    if hm == "M2 WINS" and hx == "SPATIAL" and th2 <= 60.0:
        return "TWO MEMORIES CONFIRMED (bursts over a fixed structure)"
    if hm == "M2 WINS" and hx == "NO SPATIAL" and th1 >= 40.0 and th2 >= 40.0:
        return "TWO MEMORIES CONFIRMED (two lifetimes, no structure)"
    if hm == "MB WINS" and hx == "SPATIAL":
        return "SUPERGRANULAR IMPRINT"
    if hm == "MR WINS" and hx == "SPATIAL":
        return "LARGE STRUCTURE"
    if hm in ("M1 WINS", "MS WINS") and hx == "NO SPATIAL":
        return "PURE BURSTS"
    return "MIXED"


# ------------------------------------------------------------- data
def jd(v):
    return P.jdefault(v)


def hapi_stop(dataset, log):
    """stopDate of a CDAWeb HAPI dataset (unix s), or None."""
    base = P.HAPI.rsplit("/", 1)[0] + "/info?"
    for ds in (dataset, dataset + "@0"):
        try:
            js = json.loads(P.http_get(base + urllib.parse.urlencode({"id": ds}),
                                       accept="application/json").decode())
            s = js.get("stopDate")
            if s:
                log(f"PCLK2_STOP: {ds} stopDate={s}")
                return P.to_unix(s if s.endswith("Z") else s + "Z")
        except Exception as e:  # noqa: BLE001
            log(f"PCLK2_WARN: HAPI info {ds} failed: {e!r}")
    return None


def fetch_hg2(data_dir, stop_iso, log):
    """As patchclock.fetch_hg but to a later stop date, cached under its own name."""
    cache = os.path.join(data_dir, f"patchclock2_pos_hgi_{stop_iso[:10]}.npz")
    if os.path.exists(cache):
        z = np.load(cache)
        return z["t"], z["r_au"], z["hg"], z["hgi"]
    a, b = P.to_unix(PC.POS_START), P.to_unix(stop_iso)
    out_t, out_v = [], []
    cur = a
    while cur < b:
        nxt = min(b, cur + 366 * 86400)
        q = {"id": PC.POS_DATASET, "parameters": "RAD_AU,HG_LON,HGI_LON",
             "time.min": P.iso(cur), "time.max": P.iso(nxt), "format": "csv"}
        try:
            txt = P.http_get(P.HAPI + "?" + urllib.parse.urlencode(q)).decode()
        except Exception:  # noqa: BLE001
            q2 = {"id": PC.POS_DATASET, "parameters": "RAD_AU,HG_LON,HGI_LON",
                  "start": P.iso(cur), "stop": P.iso(nxt), "format": "csv"}
            txt = P.http_get(P.HAPI + "?" + urllib.parse.urlencode(q2)).decode()
        t, v = PC.parse_hapi_cols(txt, 3)
        log(f"PCLK2_POS: {P.iso(cur)[:10]}..{P.iso(nxt)[:10]} rows={len(t)}")
        out_t.append(t)
        out_v.append(v)
        cur = nxt
    t = np.concatenate(out_t)
    v = np.concatenate(out_v)
    o = np.argsort(t, kind="stable")
    t, v = t[o], v[o]
    keep = np.r_[True, np.diff(t) > 0]
    t, v = t[keep], v[keep]
    np.savez(cache, t=t, r_au=v[:, 0], hg=v[:, 1], hgi=v[:, 2])
    return t, v[:, 0], v[:, 1], v[:, 2]


def load_encounter(enc, pt, data_dir, pos, log):
    import psp5alf as A  # noqa: PLC0415
    g0, B, meta = P.encounter_bins(enc, pt, data_dir, False, log)
    st, sv = [], []
    day = math.floor(g0 / 86400) * 86400
    while day < g0 + 2 * P.HALF_SPAN_DAYS * 86400:
        tt, aa = A.fetch_spi_day(day, data_dir, log)
        if len(tt):
            st.append(tt)
            sv.append(aa[:, 2])
        day += 86400
    spi_t = np.concatenate(st) if st else np.zeros(0)
    spi_vr = np.concatenate(sv) if sv else np.zeros(0)
    e = PC.encounter_blocks(enc, g0, B, pos, spi_t, spi_vr)
    del B
    e["spi_samples"] = int(len(spi_t))
    e["meta"] = meta
    return e


def prep_encounter(e, holdout):
    """P1 on f60 (primary) and f90, footpoint and spacecraft longitudes."""
    z, used, rb = zscore_bins(e["f60"], e["ok_fp"], e["r_rs"])
    e["z"], e["used"], e["rb"] = z, used, rb
    e["chunk"] = chunk_of(e["tc"], e["g0"])
    e["nchunk"] = int(e["chunk"].max()) + 1 if len(e["chunk"]) else 0
    ch, nc = (e["chunk"], e["nchunk"]) if holdout else (None, 1)
    e["cells"] = pair_sums(z, e["phi_fp"], e["seg"], used, rb, False, ch, nc)
    e["cells_v1"] = pair_sums(z, e["phi_fp"], e["seg"], used, rb, True).sum(axis=0)
    z90, u90, _ = zscore_bins(e["f90"], e["ok_fp"], e["r_rs"])
    e["cells_f90"] = pair_sums(z90, e["phi_fp"], e["seg"], u90, rb).sum(axis=0)
    zs, us, _ = zscore_bins(e["f60"], e["ok_sc"], e["r_rs"])
    e["cells_sc"] = pair_sums(zs, e["lon"], e["seg"], us, rb).sum(axis=0)
    e["hx"] = hx_sums(z, e["phi_fp"], e["seg"], used, rb, e["chunk"], max(e["nchunk"], 1))
    e["mf"] = PC.modelfree_sums(z, e["omega"], e["seg"], used)
    return e


def modelfree_table(E):
    MF = np.zeros((3, PC.NCLS, PC.NLAG))
    for e in E:
        MF += e["mf"]
    rows = []
    for c in range(PC.NCLS):
        n = MF[0, c]
        g = [float(MF[1, c, k] / MF[0, c, k]) if MF[0, c, k] >= 50 else None for k in range(PC.NLAG)]
        rows.append({"omega_lo": PC.OMEGA_EDGES[c],
                     "omega_hi": PC.OMEGA_EDGES[c + 1] if PC.OMEGA_EDGES[c + 1] < 1e8 else "inf",
                     "pairs": int(n.sum()), "efold_h": PC.efold_time(MF[1, c], n), "gamma_by_lag": g})
    look = {"pairs_by_encounter": {str(e["enc"]): int(e["mf"][0, PC.NCLS - 1].sum()) for e in E}}
    g80 = rows[-1]["gamma_by_lag"]
    seg = [(k, g80[k]) for k in range(17, 30) if g80[k] is not None]     # lags 3-5 h
    look["dip_lag_h_3_to_5"] = float((min(seg, key=lambda x: x[1])[0] + 1) / 6.0) if seg else None
    rr = [e["r_rs"][e["used"] & (np.abs(np.nan_to_num(e["omega"], nan=0.0)) >= 80.0)] for e in E]
    rr = np.concatenate(rr) if rr else np.zeros(0)
    look["mean_r_rs"] = float(rr.mean()) if len(rr) else None
    return rows, look


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-dir", default="/data")
    ap.add_argument("--out-dir", default="/out")
    ap.add_argument("--mag-stop", default="")
    ap.add_argument("--spi-stop", default="")
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    a = ap.parse_args(argv)
    t_start = time.time()
    os.makedirs(a.out_dir, exist_ok=True)

    def log(msg):
        print(msg, flush=True)

    import psp5alf as A  # noqa: PLC0415
    log(f"PCLK2_VERSION: {VERSION} numpy {np.__version__} sha256 {sha256_file(os.path.abspath(__file__))} "
        f"patchclock {PC.VERSION} {sha256_file(PC.__file__)} p5min {P.VERSION} psp5alf {A.VERSION}")
    mag_stop = P.to_unix(a.mag_stop) if a.mag_stop else hapi_stop(MAG_HAPI_ID, log)
    spi_stop = P.to_unix(a.spi_stop) if a.spi_stop else hapi_stop(SPI_HAPI_ID, log)
    stops = [x for x in (mag_stop, spi_stop) if x]
    data_stop = min(stops) if len(stops) == 2 else None
    pos_stop = P.iso(max(data_stop + 2 * 86400, P.to_unix(PC.POS_STOP))) if data_stop else PC.POS_STOP
    pos_t, pos_r = P.fetch_positions(stop=pos_stop)
    peris = P.find_perihelia(pos_t, pos_r)
    allp = [(i + 1, t, r) for i, (t, r) in enumerate(peris)]
    num_ok = all(any(nn == e and abs(t - P.to_unix(x)) <= 2 * 86400 for nn, t, r in allp)
                 for e, x in P.EXPECTED_PERI.items())
    log(f"PCLK2_PERIHELIA: n={len(allp)} numbering_ok={num_ok} "
        + " ".join(f"E{e}={P.iso(t)[:13]}" for e, t, r in allp))
    ht, hr, hg, hgi = fetch_hg2(a.data_dir, pos_stop, log)
    pos = PC.prep_positions(ht, hr, hgi, hg)
    half = P.HALF_SPAN_DAYS * 86400
    train = [(e, t) for e, t, r in allp if e <= TRAIN_LAST_ENC and t + half <= P.to_unix(P.MAG_STOP)]
    hold = [(e, t) for e, t, r in allp if e >= H_FIRST_ENC and data_stop is not None
            and t + half <= data_stop and t + half + 3 * 3600 <= ht[-1]]

    # --- holdout list and block counts first (PREREG section 2)
    H, H_info = [], []
    for enc, pt in hold:
        e = prep_encounter(load_encounter(enc, pt, a.data_dir, pos, log), True)
        info = {"enc": enc, "perihelion": P.iso(pt), "blocks": int(len(e["tc"])),
                "ok_fp": int(e["ok_fp"].sum()), "used": int(e["used"].sum()),
                "min_r_rs": float(np.nanmin(e["r_rs"])) if np.isfinite(e["r_rs"]).any() else None,
                "spi_samples": e["spi_samples"], "chunks": e["nchunk"], **e["meta"]}
        H_info.append(info)
        if info["used"] >= ENC_MIN:
            H.append(e)
    log("PCLK2_HOLDOUT: " + json.dumps({"mag_stop": P.iso(mag_stop) if mag_stop else None,
                                        "spi_stop": P.iso(spi_stop) if spi_stop else None,
                                        "encounters": H_info}, default=jd))

    # --- training
    T, T_info = [], []
    for enc, pt in train:
        e = prep_encounter(load_encounter(enc, pt, a.data_dir, pos, log), False)
        info = {"enc": enc, "ok_fp": int(e["ok_fp"].sum()), "used": int(e["used"].sum()),
                "used_by_rbin": [int((e["used"] & (e["rb"] == b)).sum()) for b in range(NRB)]}
        T_info.append(info)
        log("PCLK2_ENC: " + json.dumps(info, default=jd))
        if info["used"] > 0:
            T.append(e)
    g0, g0d = grade_g0(T_info, H_info)
    log(f"PCLK2_G0: {g0} " + json.dumps(g0d, default=jd))

    res = {"version": VERSION, "train_encounters": T_info, "holdout_encounters": H_info,
           "G0_detail": g0d}
    ST = sum(e["cells"][0] for e in T) if T else np.zeros((4, PC.NLAG, PC.NPHI))
    m2t, D = fit2_cells(ST)
    m1t, _ = PC.fit_cells(ST)
    bt = boot_m2([e["cells"][0] for e in T], D, a.n_boot) if m2t else {}
    res["HT"] = {"label": "TRAINING (not blind)", "M2T": m2t, "M2T_bootstrap": bt, "M1T": m1t,
                 "r2_M2T": m2t["r2"] if m2t else None, "r2_M1T": m1t["r2"] if m1t else None}
    log("PCLK2_HT: " + json.dumps(res["HT"], default=jd))
    g1, g1d = run_g1(T, D, log) if m2t else ("FAIL", {})
    res["G1"] = g1d
    models = frozen_models(m1t, m2t)
    res["frozen_models"] = [{"name": n, "params": p} for n, p in models]
    log("PCLK2_MODELS: " + json.dumps(res["frozen_models"], default=jd))

    # --- blind holdout
    if H:
        draws = chunk_draws([e["nchunk"] for e in H], a.n_boot, SEED_H)
        hm = holdout_hm(models, [e["cells"] for e in H], draws)
        hx = holdout_hx([e["hx"] for e in H], draws)
        g2, g2d = run_g2(H, draws, log)
    else:
        hm = {"grade": "NOT GRADABLE"}
        hx = {"grade": "UNRESOLVED", "D": float("nan")}
        g2, g2d = "FAIL", {}
    res["HM"], res["HX"], res["G2"] = hm, hx, g2d
    log("PCLK2_HM: " + json.dumps({k: v for k, v in hm.items() if k != "full"}, default=jd))
    log("PCLK2_HX: " + json.dumps(hx, default=jd))
    verdict = verdict2(g0, g1, g2, hm["grade"], hx["grade"], m2t)
    gated = g0 == "PASS" and g1 == "PASS" and g2 == "PASS"
    res["grades"] = {"G0": g0, "G1": g1, "G2": g2,
                     "HM": hm["grade"] if gated else "NOT GRADABLE",
                     "HX": hx["grade"] if gated else "NOT GRADABLE",
                     "HM_if_ungated": hm["grade"], "HX_if_ungated": hx["grade"],
                     "VERDICT": verdict}

    # --- reported, never graded
    rep = {}
    for name, key in (("V1_same_bin", "cells_v1"), ("f90", "cells_f90"), ("spacecraft_longitude", "cells_sc")):
        rep[name + "_train"] = fit2_cells(sum(e[key] for e in T))[0] if T else None
        rep[name + "_holdout"] = fit2_cells(sum(e[key] for e in H))[0] if H else None
    if T:
        dtr = chunk_draws([e["nchunk"] for e in T], min(a.n_boot, 200), SEED_T)
        keep, dt, dp = cells_of(ST)
        rep["HM_train_point"] = wmse_all(models, dt, dp, ST[0].ravel()[keep], ST[1].ravel()[keep])
        rep["HX_train"] = holdout_hx([e["hx"] for e in T], dtr)
        rep["modelfree_train"], rep["look_80plus_train"] = modelfree_table(T)
    if H:
        rep["modelfree_holdout"], rep["look_80plus_holdout"] = modelfree_table(H)
    res["reported_not_graded"] = rep
    res["runtime_s"] = round(time.time() - t_start, 1)
    with open(os.path.join(a.out_dir, "results.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=jd)
    log("PCLK2_GRADES: " + json.dumps(res["grades"], default=jd))
    return 0


if __name__ == "__main__":
    sys.exit(main())
