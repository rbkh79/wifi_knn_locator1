import numpy as np,pandas as pd,math,time,os,json
from scipy.optimize import minimize
src=open('/mnt/data/run_siteA_sig_ownobjective_clean.py').read(); pre=src.rsplit('\nrows=[];pars=[]\n',1)[0]; ns={}; exec(pre,ns); globals().update(ns)
OUT5='/mnt/data/SITE_A_SIG_OWNOBJ_MATCHEDRIDGE_20260819';os.makedirs(OUT5+'/results',exist_ok=True);os.makedirs(OUT5+'/code',exist_ok=True)
# Re-define smooth losses with the same P100/n quadratic prior used by MR-LDF.
def pn_prior_vec():
    b0=np.zeros(PDIM)
    for j in range(V):b0[2*j]=-80.;b0[2*j+1]=2.
    return b0
B0=pn_prior_vec()
def matched_ridge_matrix(p):
    M=ridge_matrix(p)
    for j in range(V):M[2*j,2*j]+=LAM_MR;M[2*j+1,2*j+1]+=LAM_MR
    return M
def init_ls_matched(q,rep='cell',yv=None):
    PP,YY,WW,VV,ES,EV,DC=arrays(rep);yv=YY if yv is None else yv;X,_,_=design(q,rep);sw=np.sqrt(WW);Xw=X*sw[:,None];Rm=matched_ridge_matrix(X.shape[1]);rhs=Xw.T@(yv*sw)+Rm@B0[:X.shape[1]];b=np.linalg.solve(Xw.T@Xw+Rm+1e-6*np.eye(X.shape[1]),rhs);return clipb(b)
def fit_smooth_matched(q,loss,rep='cell',yv=None,it=16):
    PP,YY,WW,VV,ES,EV,DC=arrays(rep);yv=YY if yv is None else yv;X,_,_=design(q,rep);b=init_ls_matched(q,rep,yv);Rm=matched_ridge_matrix(X.shape[1]);b0=B0[:X.shape[1]]
    for _ in range(it):
        e=X@b-yv;wr=WW*weights(e,loss);sw=np.sqrt(wr);Xw=X*sw[:,None];rhs=Xw.T@(yv*sw)+Rm@b0;nb=np.linalg.solve(Xw.T@Xw+Rm+1e-6*np.eye(X.shape[1]),rhs);nb=clipb(nb)
        if np.linalg.norm(nb-b)<1e-5:b=nb;break
        b=nb
    e=X@b-yv;reg=LAM_MR*sum((b[2*j]+80)**2+(b[2*j+1]-2)**2 for j in range(V))+LAM_ENV*(b[ENV1]**2+b[ENV2]**2)+LAM_DAY*np.sum(b[DAY0:]**2);obj=rho_mean(e,loss,WW)+reg;bh=sum(int(b[2*j+1]<=1.001 or b[2*j+1]>=5.999) for j in range(V));return obj,bh,b
old_fit=fit
def fit(q,loss,rep='cell',yv=None,full=False):
    return fit_mr(q,rep,yv,5 if full else 2) if loss=='mrldf_l2' else fit_smooth_matched(q,loss,rep,yv,24 if full else 12)
# localizer copied with own-objective ranking and common boundary rule
G=basin_grid(5.0)
def localize_matched(loss,yrc=None,ycc=None):
    yrc=yraw if yrc is None else yrc;ycc=ycell if ycc is None else ycc;rec=[]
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
def latlon(q):return lat0+math.degrees(q[1]/R),lon0+math.degrees(q[0]/(R*math.cos(math.radians(lat0))))
protocol={'site':'A','target_eNB':134620,'architecture':'sector-ID basin + own loss objective + identical P100/n prior penalty on ALL estimators','common_lambda':LAM_MR,'common_prior':[-80,2],'trust_radius_m':TRUST,'all_valid_target_RSRP_retained':True,'GT_used_in_execution':False}
json.dump(protocol,open(OUT5+'/FROZEN_PROTOCOL.json','w'),indent=2)
rows=[]
for loss in LOSSES:
    t=time.time();r=localize_matched(loss);q=np.array([r['x_m'],r['y_m']]);lat,lon=latlon(q);r['runtime_s']=time.time()-t;r['lat']=lat;r['lon']=lon;r['gt_error_m']=float(np.linalg.norm(q-qgt));rows.append(r);print('DONE',loss,round(r['gt_error_m'],3),r['boundary_hits'],flush=True)
pd.DataFrame([{k:v for k,v in r.items() if k!='beta'} for r in rows]).to_csv(OUT5+'/results/clean_posthoc.csv',index=False)
print(pd.DataFrame([{k:v for k,v in r.items() if k!='beta'} for r in rows])[['loss','gt_error_m','fit_obj','boundary_hits','MedAE_evidence']].to_string(index=False))
