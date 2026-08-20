#!/usr/bin/env python3
from pathlib import Path
import sys, time, json
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'code'))
from seb_dsl_v2 import SEBDSLv2, prepare_raw

GT = np.array([348.92700212019815, 0.23213400035643872])
data = prepare_raw(pd.read_csv(ROOT / 'local_raw_valid_audit.csv'))

t0 = time.perf_counter()
model = SEBDSLv2(data)
out = model.localize()
out['gt_error_m'] = float(np.linalg.norm(np.array([out['x_m'], out['y_m']]) - GT))
out['runtime_s'] = time.perf_counter() - t0
out['radius_audit'] = model.radius_audit

path = ROOT / 'results' / 'reproduction_v2.json'
path.write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
