#!/usr/bin/env python3
"""HMR-BS: Hierarchical Median-Robust Basin Selection for V5.2 BTS localization.

Development extension of the frozen differential-sector V5.2 localizer.
No BTS ground truth is used in any selection or fitting step.

Pipeline
--------
1) E-optimal geometry/identifiability gate from the distance-ratio Jacobian.
2) Median-propagation branch: professor-style empirical-median residual + SMR
   sector-wise log-distance consistency at each admissible coarse basin. All valid observations are retained.
3) Cross-view branch: independent local SMR refinement of pooled and
   EARFCN-1800 views; choose the basin minimizing the worst held-out view score.
4) Spatial-morphology gate: if the two branches disagree and robust residual
   Moran's I >= 0.15, use the cross-view branch; otherwise use the
   median-propagation branch.
5) Joint full differential SMR refinement restricted to half a frozen coarse
   grid cell (37.5 m) around the selected basin.

The constants are development-frozen for prospective use. Site-B GT is used
only by separate evaluation scripts after a coordinate has been saved.
"""
from __future__ import annotations
import itertools
from dataclasses import dataclass
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.spatial import cKDTree

try:
    from . import ultra_v52 as uv
except Exception:
    import ultra_v52 as uv

GEOMETRY_GAMMA = 0.03
TRUST_RADIUS_M = 37.5
MORAN_THRESHOLD = 0.15
MORAN_K = 3


def _smr_line_fit(X: np.ndarray, y: np.ndarray, max_iter: int = 40) -> np.ndarray:
    """Two-parameter SMR IRLS fit with physical n in [0.5, 8]."""
    be = np.linalg.lstsq(X, y, rcond=None)[0]
    be[1] = np.clip(be[1], 0.5, 8.0)
    for _ in range(max_iter):
        er = X @ be - y
        w = uv.weights(er, "smr")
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


def median_smr_sector_fit(data: pd.DataFrame, signal: np.ndarray, q: np.ndarray, sector_family: int) -> dict:
    """No-removal median-SMR sector fit: all valid observations are retained.

    The SMR fit uses every observation. The empirical median absolute residual
    is then used as the professor-style robust basin criterion; no MAD screen,
    trimming, masking, or deletion is performed.
    """
    idx = np.where((data.sector_family.to_numpy() == sector_family) & (data.carrier.to_numpy() == 1800))[0]
    g = data.iloc[idx]; y = np.asarray(signal, float)[idx]
    dist = np.hypot(g.x_m.to_numpy() - q[0], g.y_m.to_numpy() - q[1])
    X = np.column_stack([np.ones(len(g)), -10.0 * np.log10(np.maximum(dist, 1.0) / 100.0)])
    be = _smr_line_fit(X, y)
    er = X @ be - y
    return {
        "p100": float(be[0]), "n": float(be[1]),
        "medae": float(np.median(np.abs(er))),
        "rho": float(uv.rho_mean(er, "smr")),
        "kept": int(len(y)), "total": int(len(y)),
        "pilot_p100": float("nan"), "pilot_n": float("nan"),
    }


def _robust_plane(X: np.ndarray, y: np.ndarray) -> np.ndarray:
    be = np.linalg.lstsq(X, y, rcond=None)[0]
    for _ in range(30):
        e = X @ be - y
        w = uv.weights(e, "smr")
        nb = np.linalg.lstsq(
            X.T @ (w[:, None] * X) + 1e-8 * np.eye(X.shape[1]),
            X.T @ (w * y),
            rcond=None,
        )[0]
        if np.linalg.norm(nb - be) < 1e-7:
            return nb
        be = nb
    return be


def robust_moran_i(data: pd.DataFrame, signal: np.ndarray, k: int = MORAN_K) -> float:
    """Weighted within-cell Moran's I after an SMR spatial-plane detrend.

    This score contains no BTS GT and is used only as a morphology indicator:
    random impulsive contamination tends to destroy local residual correlation,
    whereas coherent spatial-block NLOS preserves/creates positive correlation.
    """
    values, weights = [], []
    sig = np.asarray(signal, float)
    for _, g in data.groupby("cell_id"):
        idx = g.index.to_numpy(int)
        n = len(idx)
        if n < 6:
            continue
        x = g.x_m.to_numpy(float)
        y = g.y_m.to_numpy(float)
        X = np.column_stack([
            np.ones(n),
            (x - x.mean()) / 100.0,
            (y - y.mean()) / 100.0,
        ])
        be = _robust_plane(X, sig[idx])
        e = sig[idx] - X @ be
        e = e - e.mean()
        den = float(np.sum(e * e))
        if den < 1e-9:
            continue
        kk = min(k + 1, n)
        _, nn = cKDTree(np.column_stack([x, y])).query(np.column_stack([x, y]), k=kk)
        num, W = 0.0, 0
        for i in range(n):
            for j in np.atleast_1d(nn[i])[1:]:
                num += float(e[i] * e[int(j)])
                W += 1
        if W:
            values.append((n / W) * num / den)
            weights.append(n)
    return float(np.average(values, weights=weights)) if values else float("nan")


@dataclass
class HMRBSResult:
    x_m: float
    y_m: float
    branch: str
    moran_i: float
    median_grid_index: int
    crossview_grid_index: int
    chosen_grid_index: int
    median_diagnostics: dict
    crossview_diagnostics: dict


class HMRBS:
    def __init__(self, data: pd.DataFrame):
        self.data = data.reset_index(drop=True).copy()
        self.engine = uv.Engine(self.data)
        self.signal0 = self.engine.sig0.copy()
        self._prepare_geometry_gate()

    def _prepare_geometry_gate(self):
        P = uv.make_pairs(self.data, np.arange(len(self.data)), "pool")
        self._full_pairs = P

        def gvec(q):
            x, y = q
            d2 = np.hypot(P.x2.to_numpy() - x, P.y2.to_numpy() - y)
            d3 = np.hypot(P.x3.to_numpy() - x, P.y3.to_numpy() - y)
            return -10.0 * np.log10(np.maximum(d2, 1.0) / np.maximum(d3, 1.0))

        info = []
        h = 1.0
        for q in self.engine.grid:
            x, y = q
            gx = (gvec((x + h, y)) - gvec((x - h, y))) / (2 * h)
            gy = (gvec((x, y + h)) - gvec((x, y - h))) / (2 * h)
            J = np.column_stack([gx, gy])
            info.append(float(np.linalg.eigvalsh(J.T @ J / len(J))[0]))
        self.info = np.asarray(info)
        self.info_max = float(self.info.max())
        self.admissible_ids = np.where(self.info >= GEOMETRY_GAMMA * self.info_max)[0]

    def _median_smooth_scores(self, signal: np.ndarray, q: np.ndarray):
        meds={"pool":[],"1800":[]}; sms={"pool":[],"1800":[]}
        for f in self.engine.folds:
            X=f.design(q,False); Xt=f.design(q,True); y,yt=f.ys(signal)
            be=uv.fit(X,y,f.ncat,"smr"); er=Xt@be-yt
            meds[f.view].append(float(np.median(np.abs(er))))
            sms[f.view].append(float(uv.rho_mean(er,"smr")))
        M=float(np.mean([np.mean(v) for v in meds.values() if v]))
        S=float(np.mean([np.mean(v) for v in sms.values() if v]))
        return M,S

    def _joint_refine(self, signal: np.ndarray, q0: np.ndarray) -> np.ndarray:
        q0 = np.asarray(q0, float)
        M0,S0=self._median_smooth_scores(signal,q0); M0=max(M0,1e-9);S0=max(S0,1e-9)
        def objective(q):
            q = np.asarray(q, float)
            dd = np.abs(q - q0)
            if np.any(dd > TRUST_RADIUS_M):
                return 1e6 + float(np.sum(np.maximum(dd - TRUST_RADIUS_M, 0.0) ** 2))
            M,S=self._median_smooth_scores(signal,q)
            return M/M0 + S/S0
        r = minimize(
            objective, q0, method="Nelder-Mead",
            options={"maxiter": 70, "maxfev": 120, "xatol": 0.25, "fatol": 1e-5},
        )
        return np.asarray(r.x, float)

    def median_propagation_basin(self, signal: np.ndarray) -> dict:
        rows = []
        for i in self.admissible_ids:
            q = self.engine.grid[i]
            a2 = median_smr_sector_fit(self.data, signal, q, 2)
            a3 = median_smr_sector_fit(self.data, signal, q, 3)
            boundary_hits = int(a2["n"] <= 0.5001 or a2["n"] >= 7.9999) + int(a3["n"] <= 0.5001 or a3["n"] >= 7.9999)
            rows.append({
                "i": int(i), "q": q.copy(), "sector2": a2, "sector3": a3,
                "boundary_hits": boundary_hits,
                "medae_sum": a2["medae"] + a3["medae"],
                "rho_sum": a2["rho"] + a3["rho"],
                "diff_grid_score": self.engine.score_pre(signal, int(i), "smr"),
                "info_rel": float(self.info[i] / self.info_max),
            })
        chosen = min(rows, key=lambda r: (r["boundary_hits"], r["medae_sum"], r["rho_sum"], r["diff_grid_score"]))
        return {"chosen": chosen, "rows": rows}

    def _view_score(self, signal: np.ndarray, q: np.ndarray, view: str) -> float:
        vals = []
        for f in self.engine.folds:
            if f.view != view:
                continue
            X = f.design(q, False)
            Xt = f.design(q, True)
            y, yt = f.ys(signal)
            be = uv.fit(X, y, f.ncat, "smr")
            er = Xt @ be - yt
            vals.append(uv.rho_mean(er, "smr"))
        return float(np.mean(vals))

    def _refine_view(self, signal: np.ndarray, q0: np.ndarray, view: str) -> tuple[np.ndarray, float]:
        q0 = np.asarray(q0, float)
        def objective(q):
            q = np.asarray(q, float)
            dd = np.abs(q - q0)
            if np.any(dd > TRUST_RADIUS_M):
                return 1e6 + float(np.sum(np.maximum(dd - TRUST_RADIUS_M, 0.0) ** 2))
            return self._view_score(signal, q, view)
        r = minimize(
            objective, q0, method="Nelder-Mead",
            options={"maxiter": 55, "maxfev": 90, "xatol": 0.5, "fatol": 1e-4},
        )
        return np.asarray(r.x, float), float(r.fun)

    def crossview_minimax_basin(self, signal: np.ndarray) -> dict:
        # Fast GT-free no-removal cross-view minimax evaluated directly on the frozen coarse grid.
        rows=[]
        for i in self.admissible_ids:
            q=self.engine.grid[i]
            sp=self._view_score(signal,q,"pool")
            s18=self._view_score(signal,q,"1800")
            rows.append({
                "i":int(i),"q":q.copy(),"q_pool":q.copy(),"q_1800":q.copy(),
                "score_pool":sp,"score_1800":s18,"worst_view":max(sp,s18),
                "sum_view":sp+s18,"view_agreement_m":0.0,"info_rel":float(self.info[i]/self.info_max),
            })
        chosen=min(rows,key=lambda r:(r["worst_view"],r["sum_view"],-r["info_rel"]))
        return {"chosen":chosen,"rows":rows}

    def localize(self, signal: np.ndarray) -> HMRBSResult:
        signal = np.asarray(signal, float)
        med = self.median_propagation_basin(signal)
        cv = self.crossview_minimax_basin(signal)
        med_i = med["chosen"]["i"]
        cv_i = cv["chosen"]["i"]
        I = robust_moran_i(self.data, signal)

        if med_i == cv_i:
            branch = "agreement"
            chosen = med["chosen"]
        elif np.isfinite(I) and I >= MORAN_THRESHOLD:
            branch = "crossview_minimax"
            chosen = cv["chosen"]
        else:
            branch = "median_propagation"
            chosen = med["chosen"]

        q = self._joint_refine(signal, chosen["q"])
        return HMRBSResult(
            x_m=float(q[0]), y_m=float(q[1]), branch=branch, moran_i=float(I),
            median_grid_index=int(med_i), crossview_grid_index=int(cv_i),
            chosen_grid_index=int(chosen["i"]),
            median_diagnostics=med["chosen"], crossview_diagnostics=cv["chosen"],
        )


def load_default() -> tuple[pd.DataFrame, HMRBS]:
    root = Path(__file__).resolve().parents[2]
    data = pd.read_csv(root / "data" / "prepared_site_V52_canonical.csv")
    return data, HMRBS(data)


if __name__ == "__main__":
    d, model = load_default()
    z = model.localize(model.signal0)
    print({
        "x_m": z.x_m, "y_m": z.y_m, "branch": z.branch,
        "moran_i": z.moran_i, "median_grid": z.median_grid_index,
        "crossview_grid": z.crossview_grid_index, "chosen_grid": z.chosen_grid_index,
    })
