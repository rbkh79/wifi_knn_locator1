import sys, numpy as np, pandas as pd, os
from scipy.optimize import minimize
sys.argv=['x','--mode','boundary','--condition','NONE']
ns={}; exec(open('/mnt/data/run_siteA_boundary_carrier_ablation.py').read(),ns)
ns['configure']([0,1,2],1.0)
Q=np.array(ns['QSEC']); qgt=ns['qgt']; LOSSES=ns['LOSSES']; fit2=ns['fit2']; iso2=ns['iso2']; gamma=ns['GAMMA_ISO']
rows=[]
for trust in [37.5,75.0,125.0]:
    step=5.0 if trust==37.5 else 10.0
    offs=np.arange(-trust,trust+1e-9,step); G=np.array([(Q[0]+dx,Q[1]+dy) for dx in offs for dy in offs],float)
    for loss in LOSSES:
        rec=[]
        for q in G:
            if iso2(q,'cell')<gamma: continue
            o,bh,b=fit2(q,loss,'cell',False); rec.append((bh,o,q.copy(),b))
        rec.sort(key=lambda z:(z[0],z[1])); q=rec[0][2].copy(); lo=Q-trust; hi=Q+trust
        def fo(t):
            qq=np.clip(t,lo,hi)
            if iso2(qq,'raw')<gamma:return 1e6
            o,bh,b=fit2(qq,loss,'raw',False); return o+1000*bh
        rr=minimize(fo,q,method='Nelder-Mead',options={'maxiter':50,'maxfev':90,'xatol':.25,'fatol':1e-5}); q=np.clip(rr.x,lo,hi)
        o,bh,b=fit2(q,loss,'raw',True); on_edge=bool(np.any(np.isclose(np.abs(q-Q),trust,atol=.3)))
        rows.append({'trust_m':trust,'loss':loss,'x_m':q[0],'y_m':q[1],'gt_error_m':float(np.linalg.norm(q-qgt)),'fit_obj':o,'boundary_hits':bh,'on_trust_edge':on_edge,'dx_from_Q':q[0]-Q[0],'dy_from_Q':q[1]-Q[1],'n_values':'|'.join(f'{b[2*j+1]:.5f}' for j in range(ns['V']))})
        print(trust,loss,round(rows[-1]['gt_error_m'],3),round(rows[-1]['dx_from_Q'],2),round(rows[-1]['dy_from_Q'],2),bh,on_edge,flush=True)
out='/mnt/data/SITE_A_BOUNDARY_CARRIER_ABLATION_20260819/trust_radius_diagnostic.csv';pd.DataFrame(rows).to_csv(out,index=False)
