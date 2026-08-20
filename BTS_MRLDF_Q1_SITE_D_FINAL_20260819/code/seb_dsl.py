#!/usr/bin/env python3
"""SEB-DSL: geometry-gated sector-evidence basin stabilization.

This is the simplified method used by the revised manuscript. It intentionally
omits the earlier cross-view/Moran arbitration. All physically valid samples are
retained. The code uses no BTS ground truth.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from scipy.optimize import minimize
import ultra_v52 as uv

GEOMETRY_GAMMA = 0.03
TRUST_RADIUS_M = 37.5


def prepare_raw(df: pd.DataFrame) -> pd.DataFrame:
    d = df.copy()
    d = d[(d["Accuracy"] <= 30) & (d["sector_family"].isin([2, 3]))].copy()
    d["source_file"] = d["source_file"].astype(str)
    d["cell_id"] = d["CellID"].astype(str)
    return d.reset_index(drop=True)


def _smr_line_fit(X: np.ndarray, y: np.ndarray, max_iter: int = 40) -> np.ndarray:
    be = np.linalg.lstsq(X, y, rcond=None)[0]
    be[1] = np.clip(be[1], 0.5, 8.0)
    for _ in range(max_iter):
        e = X @ be - y
        w = uv.weights(e, "smr")
        nb = np.linalg.lstsq(
            X.T @ (w[:, None] * X) + 1e-6 * np.eye(2),
            X.T @ (w * y),
            rcond=None,
        )[0]
        nb[1] = np.clip(nb[1], 0.5, 8.0)
        if np.linalg.norm(nb - be) < 1e-7:
            be = nb
            break
        be = nb
    return be


def sector_fit(data: pd.DataFrame, signal: np.ndarray, q: np.ndarray, sector: int) -> dict:
    idx = np.where((data.sector_family.to_numpy() == sector) &
                   (data.carrier.to_numpy() == 1800))[0]
    g = data.iloc[idx]
    y = np.asarray(signal, float)[idx]
    dist = np.hypot(g.x_m.to_numpy() - q[0], g.y_m.to_numpy() - q[1])
    X = np.column_stack([
        np.ones(len(g)),
        -10.0 * np.log10(np.maximum(dist, 1.0) / 100.0),
    ])
    be = _smr_line_fit(X, y)
    e = X @ be - y
    return {
        "p100": float(be[0]),
        "n": float(be[1]),
        "medae": float(np.median(np.abs(e))),
        "smr": float(uv.rho_mean(e, "smr")),
        "n_rows": int(len(y)),
    }


class SEBDSL:
    def __init__(self, data: pd.DataFrame):
        self.data = data.reset_index(drop=True).copy()
        self.engine = uv.Engine(self.data)
        self.signal0 = self.engine.sig0.copy()
        self._geometry_gate()

    def _geometry_gate(self):
        P = uv.make_pairs(self.data, np.arange(len(self.data)), "pool")
        if P is None or len(P) < 2:
            raise ValueError("Insufficient differential pairs for geometry gate")

        def gvec(q):
            x, y = q
            da = np.hypot(P.x2.to_numpy() - x, P.y2.to_numpy() - y)
            db = np.hypot(P.x3.to_numpy() - x, P.y3.to_numpy() - y)
            return -10.0 * np.log10(np.maximum(da, 1.0) / np.maximum(db, 1.0))

        h = 1.0
        info = []
        for q in self.engine.grid:
            x, y = q
            gx = (gvec((x + h, y)) - gvec((x - h, y))) / (2 * h)
            gy = (gvec((x, y + h)) - gvec((x, y - h))) / (2 * h)
            J = np.column_stack([gx, gy])
            info.append(float(np.linalg.eigvalsh(J.T @ J / len(J))[0]))
        self.info = np.asarray(info)
        self.info_max = float(self.info.max())
        self.admissible_ids = np.where(self.info >= GEOMETRY_GAMMA * self.info_max)[0]

    def _heldout_scores(self, signal: np.ndarray, q: np.ndarray) -> tuple[float, float]:
        meds, sms = [], []
        for f in self.engine.folds:
            X = f.design(q, False)
            Xt = f.design(q, True)
            y, yt = f.ys(signal)
            be = uv.fit(X, y, f.ncat, "smr")
            e = Xt @ be - yt
            meds.append(float(np.median(np.abs(e))))
            sms.append(float(uv.rho_mean(e, "smr")))
        if not meds:
            return np.inf, np.inf
        return float(np.mean(meds)), float(np.mean(sms))

    def choose_basin(self, signal: np.ndarray) -> dict:
        rows = []
        for i in self.admissible_ids:
            q = self.engine.grid[int(i)]
            a2 = sector_fit(self.data, signal, q, 2)
            a3 = sector_fit(self.data, signal, q, 3)
            hits = int(a2["n"] <= 0.5001 or a2["n"] >= 7.9999)
            hits += int(a3["n"] <= 0.5001 or a3["n"] >= 7.9999)
            rows.append({
                "i": int(i), "q": q.copy(), "sector2": a2, "sector3": a3,
                "boundary_hits": hits,
                "medae_sum": a2["medae"] + a3["medae"],
                "smr_sum": a2["smr"] + a3["smr"],
                "diff_score": self.engine.score_pre(signal, int(i), "smr"),
                "info_rel": float(self.info[int(i)] / self.info_max),
            })
        chosen = min(rows, key=lambda r: (
            r["boundary_hits"], r["medae_sum"], r["smr_sum"], r["diff_score"]
        ))
        return chosen

    def refine(self, signal: np.ndarray, q0: np.ndarray) -> np.ndarray:
        q0 = np.asarray(q0, float)
        M0, S0 = self._heldout_scores(signal, q0)
        M0, S0 = max(M0, 1e-9), max(S0, 1e-9)

        def obj(q):
            q = np.asarray(q, float)
            d = np.abs(q - q0)
            if np.any(d > TRUST_RADIUS_M):
                return 1e6 + float(np.sum(np.maximum(d - TRUST_RADIUS_M, 0.0) ** 2))
            M, S = self._heldout_scores(signal, q)
            return M / M0 + S / S0

        r = minimize(obj, q0, method="Nelder-Mead",
                     options={"maxiter": 70, "maxfev": 120, "xatol": 0.25, "fatol": 1e-5})
        return np.asarray(r.x, float)

    def localize(self, signal: np.ndarray | None = None) -> dict:
        sig = self.signal0 if signal is None else np.asarray(signal, float)
        basin = self.choose_basin(sig)
        q = self.refine(sig, basin["q"])
        return {
            "x_m": float(q[0]), "y_m": float(q[1]),
            "coarse_grid_index": int(basin["i"]),
            "coarse_x_m": float(basin["q"][0]), "coarse_y_m": float(basin["q"][1]),
            "admissible_candidates": int(len(self.admissible_ids)),
            "sector2": basin["sector2"], "sector3": basin["sector3"],
        }
