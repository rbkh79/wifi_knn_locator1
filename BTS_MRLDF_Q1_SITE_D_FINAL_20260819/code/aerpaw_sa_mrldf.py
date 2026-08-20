"""Sector-aware MR-LDF-l2 used for the AERPAW controlled-slice audit."""
from __future__ import annotations
import numpy as np
from scipy.optimize import minimize

PRIOR = np.array([-80.0, 2.0, 0.0, 0.0])
BOUNDS = [(-240.0, -30.0), (1.0, 6.0), (-35.0, 35.0), (-35.0, 35.0)]


def design(dist_m, phi_rad):
    d = np.maximum(np.asarray(dist_m, float), 1.0)
    p = np.asarray(phi_rad, float)
    return np.column_stack([
        np.ones(d.size),
        -10.0 * np.log10(d / 100.0),
        np.cos(p),
        np.sin(p),
    ])


def fit_sa_mrldf(dist_m, phi_rad, rsrp_dbm, lambda_mr=1e-3, lambda_angle=1e-3):
    X = design(dist_m, phi_rad)
    y = np.asarray(rsrp_dbm, float)
    def obj(t):
        e = X @ t - y
        return (np.median(np.abs(e))
                + lambda_mr * np.sum((t[:2] - PRIOR[:2]) ** 2)
                + lambda_angle * np.sum(t[2:] ** 2))
    starts = [PRIOR, [-75,1.5,0,0], [-85,2.5,0,0], [-80,2,5,-5]]
    best = None
    for s in starts:
        r = minimize(obj, np.asarray(s,float), method='Powell', bounds=BOUNDS,
                     options={'maxiter':2500,'xtol':1e-8,'ftol':1e-8})
        if best is None or r.fun < best.fun: best = r
    e = X @ best.x - y
    return {
        'P100': float(best.x[0]), 'n': float(best.x[1]),
        'a_cos': float(best.x[2]), 'b_sin': float(best.x[3]),
        'medae': float(np.median(np.abs(e))), 'objective': float(best.fun),
    }
