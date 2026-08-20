"""Core SEB-DSL/MR-LDF-l2 calculations used by the paper.

This file exposes the scientific steps: geometry gate, sector-wise MR-LDF,
lexicographic basin ranking (boundary hits, median residual), and a bounded
refinement hook. Dataset-specific pairing/session logic can be supplied by the caller.
"""
from __future__ import annotations
import numpy as np
from mrldf import fit_mrldf


def pair_feature(candidate_xy, pa_xy, pb_xy):
    b = np.asarray(candidate_xy, float)
    pa = np.asarray(pa_xy, float)
    pb = np.asarray(pb_xy, float)
    da = np.linalg.norm(pa - b, axis=1)
    db = np.linalg.norm(pb - b, axis=1)
    return -10.0 * np.log10(np.maximum(da, 1e-6) / np.maximum(db, 1e-6))


def pair_jacobian(candidate_xy, pa_xy, pb_xy):
    b = np.asarray(candidate_xy, float)
    pa = np.asarray(pa_xy, float)
    pb = np.asarray(pb_xy, float)
    va = b[None, :] - pa
    vb = b[None, :] - pb
    da2 = np.sum(va * va, axis=1)
    db2 = np.sum(vb * vb, axis=1)
    k = -10.0 / np.log(10.0)
    return k * (va / da2[:, None] - vb / db2[:, None])


def e_optimal_score(candidate_xy, pa_xy, pb_xy):
    J = pair_jacobian(candidate_xy, pa_xy, pb_xy)
    info = J.T @ J / max(len(J), 1)
    return float(np.linalg.eigvalsh(info).min())


def geometry_gate(candidates, pa_xy, pb_xy, gamma=0.03):
    scores = np.array([e_optimal_score(c, pa_xy, pb_xy) for c in candidates])
    thr = gamma * np.nanmax(scores)
    keep = scores >= thr
    return np.asarray(candidates)[keep], scores[keep], scores


def sector_fit(candidate_xy, receiver_xy, rsrp_dbm, **fit_kwargs):
    b = np.asarray(candidate_xy, float)
    p = np.asarray(receiver_xy, float)
    dist = np.linalg.norm(p - b[None, :], axis=1)
    return fit_mrldf(dist, rsrp_dbm, **fit_kwargs)


def boundary_hit(n, bounds=(1.0, 6.0), tol=1e-4):
    return int(abs(n - bounds[0]) <= tol or abs(n - bounds[1]) <= tol)


def rank_candidates(candidates, sector2_xy, sector2_rsrp, sector3_xy, sector3_rsrp,
                    fit_kwargs=None):
    """Return candidates sorted by the final (B, M) SEB score."""
    fit_kwargs = fit_kwargs or {}
    rows = []
    for c in np.asarray(candidates):
        f2 = sector_fit(c, sector2_xy, sector2_rsrp, **fit_kwargs)
        f3 = sector_fit(c, sector3_xy, sector3_rsrp, **fit_kwargs)
        B = boundary_hit(f2['n']) + boundary_hit(f3['n'])
        M = f2['medae'] + f3['medae']
        rows.append({"candidate": c, "B": B, "M": M, "sector2": f2, "sector3": f3})
    rows.sort(key=lambda z: (z["B"], z["M"]))
    return rows


def bounded_refine(coarse_xy, objective_fn, trust_radius=37.5, step=2.5):
    """Deterministic bounded grid refinement around the selected basin.

    The paper's production implementation may use a continuous local optimizer;
    this transparent version makes the 37.5-m trust-region rule explicit.
    """
    q = np.asarray(coarse_xy, float)
    offsets = np.arange(-trust_radius, trust_radius + 1e-9, step)
    best = (float('inf'), q.copy())
    for dx in offsets:
        for dy in offsets:
            c = q + [dx, dy]
            v = float(objective_fn(c))
            if v < best[0]:
                best = (v, c.copy())
    return best[1], best[0]
