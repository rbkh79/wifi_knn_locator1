import numpy as np,pandas as pd,math,time,os,json
from scipy.optimize import minimize
src=open('/mnt/data/run_siteA_sig_basin_clean.py').read(); pre=src.rsplit('\nresults=[]\n',1)[0]; ns={}; exec(pre,ns); globals().update(ns)
OUT4='/mnt/data/SITE_A_SIG_OWNOBJ_20260819';os.makedirs(OUT4+'/results',exist_ok=True);os.makedirs(OUT4+'/code',exist_ok=True)
G=basin_grid(5.0)
def localize_own(loss,yrc=None,ycc=None):
    yrc=yraw if yrc is None else yrc;ycc=ycell if ycc is None else ycc
    rec=[]
    for q in G:
        if iso(q,'cell')<GAMMA_ISO:continue
        o,bh,b=fit(q,loss,'cell',ycc,False);rec.append((bh,o,q.copy(),b))
    rec.sort(key=lambda z:(z[0],z[1]));q=rec[0][2].copy();lo=QSEC-TRUST;hi=QSEC+TRUST
    def fo(t):
        qq=np.clip(t,lo,hi)
        if iso(qq,'raw')<GAMMA_ISO:return 1e6
        o,bh,b=fit(qq,loss,'raw',yrc,False);return o+1000*bh
    rr=minimize(fo,q,method='Nelder-Mead',options={'maxiter':45,'maxfev':75,'xatol':.25,'fatol':1e-5});q=np.clip(rr.x,lo,hi);o,bh,b=fit(q,loss,'raw',yrc,True);M=common_evidence(q,b,'raw',yrc)
    return {'loss':loss,'x_m':float(q[0]),'y_m':float(q[1]),'fit_obj':float(o),'MedAE_evidence':float(M),'boundary_hits':int(bh),'iso':float(iso(q,'raw')),'beta':b.tolist()}
def latlon(q):
    lat=lat0+math.degrees(q[1]/R);lon=lon0+math.degrees(q[0]/(R*math.cos(math.radians(lat0))));return lat,lon
protocol={'site':'A','target_eNB':134620,'architecture':'GT-free sector-ID basin + Site-C-style own-objective estimator comparison','sector_basin_uses_RSRP':False,'sector_basin_uses_GT':False,'QSEC':[float(x) for x in QSEC],'trust_radius_m':TRUST,'ranking':'lexicographic boundary_hits then estimator own objective; exact same search for all','all_valid_target_RSRP_retained':True,'spatial_balance':'10m cell mass + GPS Accuracy','GT_used_in_execution':False}
json.dump(protocol,open(OUT4+'/FROZEN_PROTOCOL.json','w'),indent=2)
rows=[];pars=[]
for loss in LOSSES:
    t=time.time();r=localize_own(loss);q=np.array([r['x_m'],r['y_m']]);lat,lon=latlon(q);r['runtime_s']=time.time()-t;r['lat']=lat;r['lon']=lon;r['gt_error_m']=float(np.linalg.norm(q-qgt));rows.append(r);print('DONE',loss,round(r['gt_error_m'],3),r['boundary_hits'],flush=True)
    b=np.array(r['beta'])
    for j,k in enumerate(keys):pars.append({'loss':loss,'view':j,'PCI':k[2],'EARFCN':k[3],'LocalCellID':k[4],'P100':b[2*j],'n':b[2*j+1]})
pd.DataFrame([{k:v for k,v in r.items() if k!='beta'} for r in rows]).to_csv(OUT4+'/results/clean_posthoc.csv',index=False);pd.DataFrame(pars).to_csv(OUT4+'/results/params.csv',index=False)
print(pd.DataFrame([{k:v for k,v in r.items() if k!='beta'} for r in rows])[['loss','gt_error_m','fit_obj','boundary_hits','MedAE_evidence','lat','lon']].to_string(index=False))
