# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. Written by AI agents working for MV2 of Munim, Inc.
"""Unit tests for patchclock2 0.2.0 (synthetic data only, no network).
Import failures are test failures, never silent skips."""
import math
import os
import sys
import unittest

_HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (os.path.join(os.path.dirname(_HERE), "psp5min"),
           os.path.join(os.path.dirname(_HERE), "alfven"), _HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

IMPORT_ERROR = None
try:
    import numpy as np
    import patchclock2 as M
    PC = M.PC
except Exception as exc:  # noqa: BLE001
    IMPORT_ERROR = repr(exc)


def fake_track(n, seed, rate_max=4.0, period_h=48.0):
    t = (np.arange(n) + 0.5) * PC.BLOCK_S
    th = t / 3600.0
    rate = 0.5 * rate_max * (1.0 - np.cos(2 * np.pi * (th + 7.0 * seed) / period_h))
    phi = np.cumsum(rate) * (PC.BLOCK_S / 3600.0)
    return t, phi


def model_cells(c0, comps):
    """Noise-free cell table (4, NLAG, NPHI) from c0 + sum c_k (1 - exp(...))."""
    S = np.zeros((4, PC.NLAG, PC.NPHI))
    mids = 0.5 * (PC.DPHI_EDGES[:-1] + np.minimum(PC.DPHI_EDGES[1:], 200.0))
    for k in range(PC.NLAG):
        dt = (k + 1) * PC.BLOCK_S / 3600.0
        for j in range(PC.NPHI):
            g = c0 + sum(c * (1.0 - math.exp(-dt / tau - mids[j] / th)) for tau, th, c in comps)
            S[:, k, j] = (100.0, 100.0 * g, 100.0 * dt, 100.0 * mids[j])
    return S


class TestImport(unittest.TestCase):
    def test_00_import(self):
        self.assertIsNone(IMPORT_ERROR, IMPORT_ERROR)
        self.assertEqual(M.VERSION, "0.2.0")
        self.assertEqual(len(M.TAU2), 31)
        self.assertAlmostEqual(float(M.TAU2[0]), 0.25)
        self.assertAlmostEqual(float(M.THETA2[-1]), 2000.0)


@unittest.skipIf(IMPORT_ERROR is not None, "import failed (see test_00_import)")
class TestPatchclock2(unittest.TestCase):

    def test_rbin_of(self):
        r = np.array([0.0, 9.86, 15.0, 19.99, 20.0, 25.0, 34.9, 35.0, 50.0, 50.01, np.nan, -1.0])
        self.assertEqual(M.rbin_of(r).tolist(), [0, 0, 1, 1, 2, 3, 3, 4, 4, -1, -1, -1])

    def test_zscore_bins(self):
        rng = np.random.default_rng(1)
        n = 400
        r = np.where(np.arange(n) < 300, 12.0, 30.0)
        r[:20] = 17.0                                       # 20 blocks in bin 1: dropped
        a = rng.normal(5.0, 2.0, n) + np.where(r > 25, 10.0, 0.0)
        ok = np.ones(n, bool)
        z, used, rb = M.zscore_bins(a, ok, r)
        self.assertFalse(used[:20].any())
        for b in (0, 3):
            m = used & (rb == b)
            self.assertGreaterEqual(m.sum(), 50)
            self.assertAlmostEqual(float(z[m].mean()), 0.0, places=9)
            self.assertAlmostEqual(float(z[m].std()), 1.0, places=9)
        z2, used2, _ = M.zscore_bins(a[:150], ok[:150], r[:150])   # < 200 usable: none
        self.assertFalse(used2.any())

    def test_pair_sums_match_v01_and_chunks(self):
        rng = np.random.default_rng(2)
        n = 600
        t, phi = fake_track(n, 0)
        z = rng.standard_normal(n)
        z[::17] = np.nan
        seg = np.where(np.arange(n) < 400, 0, 1)
        used = np.isfinite(z)
        rb = np.zeros(n, np.int64)
        S1 = PC.cell_sums(z, phi, seg, used)
        ch = M.chunk_of(t, 0.0)
        S2 = M.pair_sums(z, phi, seg, used, rb, False, ch, int(ch.max()) + 1)
        self.assertEqual(S2.shape[0], int(ch.max()) + 1)
        self.assertTrue(np.allclose(S2.sum(axis=0), S1))
        # chunk of the FIRST block: pair (143, 144) has lag 1 and first block in chunk 0
        self.assertEqual(int(ch[143]), 0)
        self.assertEqual(int(ch[144]), 1)
        rb2 = np.where(np.arange(n) % 2 == 0, 0, 1)
        S3 = M.pair_sums(z, phi, seg, used, rb2, True)[0]
        self.assertEqual(float(S3[0, 0].sum()), 0.0)        # lag 1 always crosses bins
        self.assertGreater(float(S3[0, 1].sum()), 0.0)

    def test_hx_sums_and_stat(self):
        n = 200
        z = np.zeros(n)
        z[::2] = 1.0
        phi = np.zeros(n)
        phi[100:] = 20.0
        seg = np.zeros(n, np.int64)
        rb = np.zeros(n, np.int64)
        H = M.hx_sums(z, phi, seg, np.ones(n, bool), rb)[0]
        self.assertEqual(M.hx_bin_of_lag(5), -1)
        self.assertEqual(M.hx_bin_of_lag(6), 0)
        self.assertEqual(M.hx_bin_of_lag(35), 4)
        self.assertEqual(M.hx_bin_of_lag(36), -1)
        # lag 6 (bin 0): near pairs = 2*(100-6)=188, far = 6, gamma 0 (even lag)
        self.assertEqual(int(H[0, 0, 0]), 188 + 2 * 0 + (100 - 7) * 2 + (100 - 8) * 2 + (100 - 9) * 2
                         + (100 - 10) * 2 + (100 - 11) * 2)
        Hs = np.zeros((2, 2, 5))
        Hs[0, 0] = [200, 200, 200, 50, 200]
        Hs[1, 0] = [100, 100, 100, 100, 99]
        Hs[0, 1] = Hs[0, 0] * 0.5
        Hs[1, 1] = Hs[1, 0] * 0.8
        self.assertEqual(M.hx_valid_bins(Hs).tolist(), [True, True, True, False, False])
        self.assertAlmostEqual(M.hx_stat(Hs), 0.3)
        Hs[1, 0, 2] = 10
        self.assertTrue(math.isnan(M.hx_stat(Hs)))           # only 2 bins left

    def test_grade_hx(self):
        self.assertEqual(M.grade_hx(0.3, [0.1, 0.5]), "SPATIAL")
        self.assertEqual(M.grade_hx(0.05, [0.01, 0.09]), "UNRESOLVED")
        self.assertEqual(M.grade_hx(0.02, [-0.03, 0.08]), "NO SPATIAL")
        self.assertEqual(M.grade_hx(0.05, [-0.03, 0.12]), "UNRESOLVED")
        self.assertEqual(M.grade_hx(float("nan"), [0.1, 0.5]), "UNRESOLVED")
        self.assertEqual(M.grade_hx(0.3, None), "UNRESOLVED")

    def test_fit_m2_recovers_grid_truth(self):
        t1, t2 = float(M.TAU2[8]), float(M.TAU2[-1])        # ~1.15 h burst, no lifetime
        h1, h2 = float(M.THETA2[-1]), float(M.THETA2[17])   # no size, ~ structure
        S = model_cells(0.1, [(t1, h1, 0.5), (t2, h2, 0.4)])
        f, D = M.fit2_cells(S)
        self.assertIsNotNone(f)
        self.assertAlmostEqual(f["tau1_h"], t1, places=6)
        self.assertAlmostEqual(f["theta1_deg"], h1, places=6)
        self.assertAlmostEqual(f["tau2_h"], t2, places=6)
        self.assertAlmostEqual(f["theta2_deg"], h2, places=6)
        self.assertAlmostEqual(f["c0"], 0.1, places=4)
        self.assertAlmostEqual(f["c1"], 0.5, places=4)
        self.assertAlmostEqual(f["c2"], 0.4, places=4)
        self.assertGreater(f["r2"], 0.999999)
        self.assertEqual(f["tau2_at_grid_max"], 1)
        self.assertEqual(f["theta1_at_grid_max"], 1)

    def test_fit_m2_two_lifetimes_order(self):
        ta, tb = float(M.TAU2[20]), float(M.TAU2[6])         # given out of order
        S = model_cells(0.2, [(ta, 2000.0, 0.3), (tb, 2000.0, 0.6)])
        f, _ = M.fit2_cells(S)
        self.assertAlmostEqual(f["tau1_h"], tb, places=6)
        self.assertAlmostEqual(f["tau2_h"], ta, places=6)
        self.assertAlmostEqual(f["c1"], 0.6, places=4)

    def test_fit_m2_sign_rules(self):
        S = model_cells(0.5, [])                             # flat: no positive pair
        S[1] += 0.0
        f, _ = M.fit2_cells(S)
        if f is not None:
            self.assertGreater(f["c1"], 0)
            self.assertGreater(f["c2"], 0)
            self.assertGreaterEqual(f["c0"], 0)
        S2 = model_cells(1.0, [(2.0, 2000.0, -0.5)])         # decreasing: c > 0 impossible
        f2, _ = M.fit2_cells(S2)
        self.assertIsNone(f2)

    def test_boot_m2_runs(self):
        cells = [model_cells(0.1, [(1.0, 2000.0, 0.5), (2000.0, 7.5, 0.4)]) * s for s in (1.0, 2.0, 3.0)]
        D = M.design2(sum(cells))
        b = M.boot_m2(cells, D, n_boot=20, seed=5)
        self.assertEqual(b["n_ok"], 20)
        lo, hi = b["tau1_h_95"]
        self.assertTrue(lo <= hi)

    def test_nnls_small(self):
        x = np.linspace(0, 1, 50)
        A = np.stack([np.ones(50), x], axis=1)
        w = np.ones(50)
        sse, c = M.nnls_small(A, w, 0.2 + 0.7 * x)
        self.assertAlmostEqual(sse, 0.0, places=12)
        self.assertTrue(np.allclose(c, [0.2, 0.7]))
        sse2, c2 = M.nnls_small(A, w, 1.0 - 0.5 * x)          # negative slope -> c1 = 0
        self.assertEqual(c2[1], 0.0)
        self.assertAlmostEqual(c2[0], 0.75, places=9)

    def test_frozen_models_and_wmse(self):
        m1t = {"tau_h": 1.5, "theta_deg": 300.0}
        m2t = {"tau1_h": 1.0, "theta1_deg": 2000.0, "tau2_h": 2000.0, "theta2_deg": 7.5}
        models = M.frozen_models(m1t, m2t)
        self.assertEqual([m[0] for m in models], list(M.MODEL_ORDER))
        S = model_cells(0.1, [(1.0, 2000.0, 0.5), (2000.0, 7.5, 0.4)])
        keep, dt, dp = M.cells_of(S)
        r = M.wmse_all(models, dt, dp, S[0].ravel()[keep], S[1].ravel()[keep])
        self.assertAlmostEqual(r["M2T"]["wmse"], 0.0, places=10)
        self.assertTrue(all(r[k]["wmse"] > r["M2T"]["wmse"] for k in M.MODEL_ORDER if k != "M2T"))

    def test_grade_hm_and_verdict(self):
        self.assertEqual(M.grade_hm({"M2T": 0.97, "M1": 0.03}), ("M2 WINS", []))
        self.assertEqual(M.grade_hm({"MR": 0.96, "M2T": 0.04}), ("MR WINS", []))
        self.assertEqual(M.grade_hm({"MR": 0.5, "M2T": 0.3, "M1": 0.2}),
                         ("NO CLEAR WINNER", ["M2T", "MR"]))
        m2t = {"theta1_deg": 2000.0, "theta2_deg": 8.0}
        self.assertTrue(M.verdict2("PASS", "PASS", "PASS", "M2 WINS", "SPATIAL", m2t).startswith("TWO MEMORIES"))
        self.assertEqual(M.verdict2("PASS", "PASS", "PASS", "M2 WINS", "NO SPATIAL", m2t), "MIXED")
        m2b = {"theta1_deg": 2000.0, "theta2_deg": 2000.0}
        self.assertTrue(M.verdict2("PASS", "PASS", "PASS", "M2 WINS", "NO SPATIAL", m2b).startswith("TWO MEMORIES"))
        self.assertEqual(M.verdict2("PASS", "PASS", "PASS", "MB WINS", "SPATIAL", m2t), "SUPERGRANULAR IMPRINT")
        self.assertEqual(M.verdict2("PASS", "PASS", "PASS", "MR WINS", "SPATIAL", m2t), "LARGE STRUCTURE")
        self.assertEqual(M.verdict2("PASS", "PASS", "PASS", "MS WINS", "NO SPATIAL", m2t), "PURE BURSTS")
        self.assertEqual(M.verdict2("PASS", "FAIL", "PASS", "M2 WINS", "SPATIAL", m2t), "NOT GRADABLE")
        self.assertEqual(M.verdict2("PASS", "PASS", "FAIL", "M2 WINS", "SPATIAL", m2t), "NOT GRADABLE")

    def test_g1_pass_and_g0(self):
        ok6 = {"tau1_h": 1.2, "theta1_deg": 2000.0, "tau2_h": 40.0, "theta2_deg": 8.0}
        self.assertTrue(M.g1_pass("S6", ok6))
        self.assertFalse(M.g1_pass("S6", dict(ok6, tau2_h=10.0)))
        ok7 = {"tau1_h": 0.9, "theta1_deg": 2000.0, "tau2_h": 30.0, "theta2_deg": 500.0}
        self.assertTrue(M.g1_pass("S7", ok7))
        self.assertFalse(M.g1_pass("S7", dict(ok7, theta2_deg=20.0)))
        ok8 = {"tau1_h": 1.0, "theta1_deg": 2000.0, "tau2_h": 2000.0, "theta2_deg": 30.0}
        self.assertTrue(M.g1_pass("S8", ok8))
        self.assertFalse(M.g1_pass("S8", None))
        T = [{"enc": e, "used": 300} for e in range(1, 28)]
        H = [{"enc": 28, "used": 400}, {"enc": 29, "used": 250}]
        self.assertEqual(M.grade_g0(T, H)[0], "PASS")
        self.assertEqual(M.grade_g0(T, H[:1])[0], "FAIL")
        self.assertEqual(M.grade_g0(T, [{"enc": 28, "used": 400}, {"enc": 29, "used": 150}])[0], "FAIL")

    def test_chunk_draws(self):
        d1 = M.chunk_draws([14, 3], n_boot=5, seed=7)
        d2 = M.chunk_draws([14, 3], n_boot=5, seed=7)
        self.assertEqual(len(d1), 5)
        for a, b in zip(d1, d2):
            self.assertTrue(np.array_equal(a[0], b[0]))
            self.assertEqual(float(a[0].sum()), 14.0)
            self.assertEqual(float(a[1].sum()), 3.0)
        arrs = [np.ones((14, 2, 2, 5)), 2 * np.ones((3, 2, 2, 5))]
        R = M.replicate_sum(arrs, d1[0])
        self.assertTrue(np.allclose(R, 14 + 6))

    def _hx_pipeline(self, comps, seed, n_tracks=6, n=900):
        rng = np.random.default_rng(seed)
        arrs, nch = [], []
        for i in range(n_tracks):
            t, phi = fake_track(n, i, rate_max=8.0, period_h=36.0)
            e = {"used": np.ones(n, bool), "tc": t, "phi_fp": phi, "r_rs": np.full(n, 12.0),
                 "rb": np.zeros(n, np.int64), "seg": np.zeros(n, np.int64)}
            z, used, rb = M.inject(e, comps, 1.0, 0.5, rng)
            ch = M.chunk_of(t, 0.0)
            arrs.append(M.hx_sums(z, phi, e["seg"], used, rb, ch, int(ch.max()) + 1))
            nch.append(int(ch.max()) + 1)
        return M.holdout_hx(arrs, M.chunk_draws(nch, n_boot=200, seed=seed))

    def test_hx_injection_spatial_vs_temporal(self):
        sp = self._hx_pipeline(((math.inf, 5.0),), 31)
        self.assertGreater(sp["D"], 0.2, sp)
        tm = self._hx_pipeline(((5.0, math.inf),), 32)
        self.assertLess(abs(tm["D"]), 0.15, tm)
        self.assertNotEqual(tm["grade"], "SPATIAL")

    def test_g1_style_injection_recovers_two_lifetimes(self):
        rng = np.random.default_rng(41)
        tot = np.zeros((4, PC.NLAG, PC.NPHI))
        for i in range(6):
            t, phi = fake_track(900, i, rate_max=8.0, period_h=36.0)
            e = {"used": np.ones(900, bool), "tc": t, "phi_fp": phi, "r_rs": np.full(900, 12.0),
                 "rb": np.zeros(900, np.int64), "seg": np.zeros(900, np.int64)}
            z, used, rb = M.inject(e, ((1.0, math.inf), (24.0, math.inf)), 0.5, 0.5, rng)
            tot += M.pair_sums(z, phi, e["seg"], used, rb)[0]
        f, _ = M.fit2_cells(tot)
        self.assertIsNotNone(f)
        self.assertTrue(0.5 <= f["tau1_h"] <= 2.0, f)
        self.assertGreaterEqual(f["theta1_deg"], 40.0, f)


if __name__ == "__main__":
    unittest.main()
