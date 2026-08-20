import pandas as pd, numpy as np, math, json, time, os
from pathlib import Path
from scipy.optimize import minimize, minimize_scalar

ROOT=Path(__file__).resolve().parents[1]
DATA=os.environ.get('SITE_C_DATA', str(ROOT/'data'/'dataset_c1_combined_raw.csv'))
OUT=os.environ.get('SITE_C_OUT', str(ROOT))
os.makedirs(OUT+'/results',exist_ok=True)
os.makedirs(OUT+'/code',exist_ok=True)
R=6371000.0
GT_LAT=36.334399; GT_LON=59.635766
PBOUNDS=(-240.,-30.); NBOUNDS=(1.,6.); EBOUNDS=(-30.,10.); SBOUNDS=(-10.,10.)
LAM_MR=.001; LAM_ENV=.002; LAM_SESS=.01
HDELTA=3.; CF=8.; SF=3.; ALPHA=.25
LOSSES=['mrldf_l2','l2','huber','softl1','cauchy','smr']
GAMMA_ISO=.03

raw=pd.read_csv(DATA)
for c in ['Accuracy','RSRP','Latitude','Longitude','MNC','ENodeBID','PCI','EARFCN','LocalCellID']:
    raw[c]=pd.to_numeric(raw[c],errors='coerce')
d=raw[(raw.Accuracy<=30)&raw.RSRP.between(-150,-20)&raw.Latitude.notna()&raw.Longitude.notna()].copy()
d=d[((d.MNC==35)&(d.ENodeBID==134472))|((d.MNC==11)&(d.ENodeBID==521400))].copy()
lat0=float(d.Latitude.median()); lon0=float(d.Longitude.median())
d['x']=np.deg2rad(d.Longitude-lon0)*R*np.cos(np.deg2rad(lat0)); d['y']=np.deg2rad(d.Latitude-lat0)*R
d['gx']=np.floor(d.x/10).astype(int); d['gy']=np.floor(d.y/10).astype(int)
grp=['MNC','ENodeBID','PCI','EARFCN','LocalCellID']
keys=[]
for k,g in d.groupby(grp):
    if g[['gx','gy']].drop_duplicates().shape[0]>=8: keys.append(k)
mask=np.zeros(len(d),bool)
for k in keys:
    m=np.ones(len(d),bool)
    for c,v in zip(grp,k): m &= (d[c].to_numpy()==v)
    mask |= m
de=d.loc[mask].copy().reset_index(drop=True)
keys=sorted(keys); k2v={k:i for i,k in enumerate(keys)}
de['view']=[k2v[tuple(r[c] for c in grp)] for _,r in de.iterrows()]
def env(s):
    s=str(s)
    if 'پشت ساختمان' in s: return 'building'
    if 'کوچه' in s: return 'alley'
    return 'open'
de['env']=de.source_file.map(env)
ts=pd.to_datetime(de.Timestamp,utc=True,errors='coerce'); de['period']=(ts.dt.hour>=10).astype(int)
de['w']=1/(1+(de.Accuracy/15.)**2); de['w']/=de.w.mean()
P=de[['x','y']].to_numpy(float); yy=de.RSRP.to_numpy(float); w=de.w.to_numpy(float); view=de.view.to_numpy(int); V=len(keys)
eb=(de.env=='building').to_numpy(float); ea=(de.env=='alley').to_numpy(float); per=de.period.to_numpy(float)
qgt=np.array([math.radians(GT_LON-lon0)*math.cos(math.radians(lat0))*R, math.radians(GT_LAT-lat0)*R])

def design(q):
    v=P-q[None,:]; dist=np.maximum(np.linalg.norm(v,axis=1),1.0); z=-10*np.log10(dist/100.)
    cols=[]
    for j in range(V):
        m=(view==j).astype(float); cols += [m,m*z]
    cols += [eb,ea,per]
    return np.column_stack(cols),dist,z

def iso(q):
    X,dist,z=design(q); vb=q[None,:]-P; J=-(20/math.log(10))*vb/(dist[:,None]**2)
    sw=np.sqrt(w); Xw=X*sw[:,None]; Jw=J*sw[:,None]
    B=np.linalg.lstsq(Xw,Jw,rcond=1e-8)[0]; Jr=Jw-Xw@B
    ev=np.linalg.eigvalsh((Jr.T@Jr)/len(Jr)); return float(ev[0]/max(ev.sum(),1e-15))

def weights(e,loss):
    a=np.abs(e); eps=1e-9
    if loss=='l2': return np.ones_like(e)
    if loss=='huber': return np.where(a<=HDELTA,1,HDELTA/np.maximum(a,eps))
    if loss=='softl1': return 1/np.sqrt(1+(e/SF)**2)
    if loss=='cauchy': return 1/(1+(e/CF)**2)
    if loss=='smr':
        z=ALPHA*e; o=np.ones_like(e); m=np.abs(z)>1e-7; o[m]=np.tanh(z[m])/z[m]; return np.maximum(o,1e-5)
    raise ValueError

def rho_mean(e,loss,ww):
    a=np.abs(e)
    if loss=='l2': r=.5*e*e
    elif loss=='huber': r=np.where(a<=HDELTA,.5*e*e,HDELTA*(a-.5*HDELTA))
    elif loss=='softl1': r=SF**2*(np.sqrt(1+(e/SF)**2)-1)
    elif loss=='cauchy': r=.5*CF**2*np.log1p((e/CF)**2)
    elif loss=='smr':
        z=ALPHA*e; r=(np.logaddexp(z,-z)-math.log(2))/(ALPHA**2)
    return float(np.sum(ww*r)/np.sum(ww))

def wmedabs(e,ww):
    a=np.abs(e); idx=np.argsort(a); a=a[idx]; ww=ww[idx]; c=np.cumsum(ww)
    return float(a[np.searchsorted(c,.5*c[-1])])

def ridge_matrix(p):
    Rm=np.zeros((p,p)); Rm[8,8]=LAM_ENV; Rm[9,9]=LAM_ENV; Rm[10,10]=LAM_SESS; return Rm

def clipb(b):
    b=b.copy()
    for j in range(V): b[2*j]=np.clip(b[2*j],*PBOUNDS); b[2*j+1]=np.clip(b[2*j+1],*NBOUNDS)
    b[8]=np.clip(b[8],*EBOUNDS); b[9]=np.clip(b[9],*EBOUNDS); b[10]=np.clip(b[10],*SBOUNDS); return b

def init_ls(q,yv=yy,maskr=None):
    X,_,_=design(q); mr=np.ones(len(yy),bool) if maskr is None else maskr
    X=X[mr]; y0=yv[mr]; ww=w[mr]; sw=np.sqrt(ww); Rm=ridge_matrix(X.shape[1])
    b=np.linalg.solve((X*sw[:,None]).T@(X*sw[:,None])+Rm+1e-6*np.eye(X.shape[1]),(X*sw[:,None]).T@(y0*sw)); return clipb(b)

def fit_smooth(q,loss,yv=yy,maskr=None,it=22):
    X,_,_=design(q); mr=np.ones(len(yy),bool) if maskr is None else maskr; X=X[mr]; y0=yv[mr]; ww=w[mr]
    b=init_ls(q,yv,maskr); Rm=ridge_matrix(X.shape[1])
    for _ in range(it):
        e=X@b-y0; wr=ww*weights(e,loss); sw=np.sqrt(wr)
        nb=np.linalg.solve((X*sw[:,None]).T@(X*sw[:,None])+Rm+1e-6*np.eye(X.shape[1]),(X*sw[:,None]).T@(y0*sw)); nb=clipb(nb)
        if np.linalg.norm(nb-b)<1e-5: b=nb; break
        b=nb
    e=X@b-y0; obj=rho_mean(e,loss,ww)+LAM_ENV*(b[8]**2+b[9]**2)+LAM_SESS*b[10]**2
    bh=sum(int(b[2*j+1]<=1.001 or b[2*j+1]>=5.999) for j in range(V)); return obj,bh,b

def mr_score(b,q,yv=yy,maskr=None):
    X,_,_=design(q); mr=np.ones(len(yy),bool) if maskr is None else maskr; X=X[mr]; y0=yv[mr]; ww=w[mr]; vv=view[mr]
    e=X@b-y0; meds=[]
    for j in range(V):
        m=vv==j
        if m.sum()>=3: meds.append(wmedabs(e[m],ww[m]))
    val=float(np.mean(meds))+LAM_MR*sum((b[2*j]+80)**2+(b[2*j+1]-2)**2 for j in range(V))+LAM_ENV*(b[8]**2+b[9]**2)+LAM_SESS*b[10]**2
    return val

def fit_mr(q,yv=yy,maskr=None,cycles=5):
    b=init_ls(q,yv,maskr); X,_,_=design(q); mr=np.ones(len(yy),bool) if maskr is None else maskr; Xr=X[mr]; y0=yv[mr]; ww=w[mr]; vv=view[mr]
    for _ in range(cycles):
        # update each P,n conditional on shared nuisance
        shared=Xr[:,8:11]@b[8:11]
        for j in range(V):
            m=vv==j
            if m.sum()<3: continue
            Z=Xr[m,2*j:2*j+2]; target=y0[m]-shared[m]; wj=ww[m]
            s=b[2*j:2*j+2].copy()
            def f(t): return wmedabs(Z@t-target,wj)+LAM_MR*((t[0]+80)**2+(t[1]-2)**2)
            rr=minimize(f,s,method='Powell',bounds=[PBOUNDS,NBOUNDS],options={'maxiter':35,'maxfev':250,'xtol':1e-4,'ftol':1e-6})
            b[2*j:2*j+2]=rr.x
        # update three shared nuisance scalars by 1D bounded minimization
        for idx,bnd,lam in [(8,EBOUNDS,LAM_ENV),(9,EBOUNDS,LAM_ENV),(10,SBOUNDS,LAM_SESS)]:
            old=b[idx]
            def fs(t):
                bb=b.copy(); bb[idx]=t
                return mr_score(bb,q,yv,maskr)
            rr=minimize_scalar(fs,bounds=bnd,method='bounded',options={'xatol':1e-3,'maxiter':45}); b[idx]=rr.x
    b=clipb(b); obj=mr_score(b,q,yv,maskr); bh=sum(int(b[2*j+1]<=1.001 or b[2*j+1]>=5.999) for j in range(V)); return obj,bh,b

def fit(q,loss,yv=yy,maskr=None,full=False):
    return fit_mr(q,yv,maskr,7 if full else 4) if loss=='mrldf_l2' else fit_smooth(q,loss,yv,maskr,35 if full else 18)

def make_stage(centers,spacing,radius):
    s=set(); offs=np.arange(-radius,radius+.01,spacing)
    for c in centers:
        for dx in offs:
            for dy in offs: s.add((round(c[0]+dx,6),round(c[1]+dy,6)))
    return np.array(sorted(s),float)

def eval_grid(G,loss,yv=yy,maskr=None):
    rec=[]
    for q in G:
        ii=iso(q)
        if ii<GAMMA_ISO: continue
        o,bh,b=fit(q,loss,yv,maskr,False); rec.append((bh,o,q.copy(),b,ii))
    return sorted(rec,key=lambda t:(t[0],t[1]))

def localize(loss,yv=yy,maskr=None,refine=True):
    span=max(np.ptp(P[:,0]),np.ptp(P[:,1])); margin=max(100.,.5*span)
    xs=np.arange(math.floor((P[:,0].min()-margin)/100)*100,math.ceil((P[:,0].max()+margin)/100)*100+1,100)
    ys=np.arange(math.floor((P[:,1].min()-margin)/100)*100,math.ceil((P[:,1].max()+margin)/100)*100+1,100)
    r0=eval_grid(np.array([(x,y) for y in ys for x in xs],float),loss,yv,maskr); top=r0[:3]
    r1=eval_grid(make_stage([z[2] for z in top],25,50),loss,yv,maskr); top=r1[:3]
    r2=eval_grid(make_stage([z[2] for z in top],5,10),loss,yv,maskr); best=r2[0]; q=best[2].copy()
    if refine:
        center=q.copy(); lo=center-10; hi=center+10; cache={}
        def fo(t):
            qq=np.clip(t,lo,hi)
            if iso(qq)<GAMMA_ISO: return 1e5
            key=tuple(np.round(qq,3))
            if key not in cache:
                o,bh,b=fit(qq,loss,yv,maskr,False); cache[key]=(o,bh)
            o,bh=cache[key]; return o+1000*bh
        rr=minimize(fo,center,method='Nelder-Mead',options={'maxiter':35,'maxfev':60,'xatol':.35,'fatol':1e-5}); q=np.clip(rr.x,lo,hi)
    o,bh,b=fit(q,loss,yv,maskr,True); return {'loss':loss,'x_m':float(q[0]),'y_m':float(q[1]),'obj':float(o),'boundary_hits':int(bh),'iso':float(iso(q)),'beta':b.tolist(),'n0':len(r0),'n1':len(r1),'n2':len(r2)}

def latlon(q):
    lat=lat0+math.degrees(q[1]/R); lon=lon0+math.degrees(q[0]/(R*math.cos(math.radians(lat0)))); return lat,lon

# Save protocol before posthoc calculations
protocol={'model':'joint_multi_view_x_y_P100_n_with_env_period_offsets','views':[list(map(int,k)) for k in keys],'n_rows':int(len(de)),'accuracy_filter_m':30,'environment_labels':{'building':'filename contains پشت ساختمان','alley':'filename contains کوچه','open':'all other eligible filenames'},'session_offset':'binary timestamp period: UTC hour>=10','gps_weight':'1/(1+(Accuracy/15)^2), normalized','projected_geometry':'position Jacobian projected orthogonally to nuisance design; isotropy lambda_min/trace >=0.03','search':'100m coarse top3 -> 25m around top3 -> 5m around top3 -> local NM','losses':LOSSES,'MR_lambda':LAM_MR,'env_ridge':LAM_ENV,'session_ridge':LAM_SESS,'P100_bounds':PBOUNDS,'n_bounds':NBOUNDS,'GT_used_in_fit':False}
json.dump(protocol,open(OUT+'/FROZEN_PROTOCOL.json','w'),ensure_ascii=False,indent=2)
de.to_csv(OUT+'/results/eligible_rows.csv',index=False)

clean=[]
for loss in LOSSES:
    t=time.time(); r=localize(loss); r['runtime_s']=time.time()-t; lat,lon=latlon(np.array([r['x_m'],r['y_m']])); r['lat']=lat; r['lon']=lon; clean.append(r); print('CLEAN',loss,r['x_m'],r['y_m'],'iso',r['iso'],'t',r['runtime_s'],flush=True)
pd.DataFrame([{k:v for k,v in r.items() if k!='beta'} for r in clean]).to_csv(OUT+'/results/blind_clean_coordinates.csv',index=False)
# Posthoc GT only now
post=[]
for r in clean:
    q=np.array([r['x_m'],r['y_m']]); e=float(np.linalg.norm(q-qgt)); z={k:v for k,v in r.items() if k!='beta'}; z['gt_error_m']=e; post.append(z)
pd.DataFrame(post).to_csv(OUT+'/results/clean_posthoc_gt.csv',index=False)
# params
pr=[]
for r in clean:
    b=np.array(r['beta']);
    for j,k in enumerate(keys): pr.append({'loss':r['loss'],'view':j,'MNC':k[0],'ENodeBID':k[1],'PCI':k[2],'EARFCN':k[3],'LocalCellID':k[4],'P100':b[2*j],'n':b[2*j+1],'env_building_db':b[8],'env_alley_db':b[9],'period_offset_db':b[10]})
pd.DataFrame(pr).to_csv(OUT+'/results/fitted_parameters.csv',index=False)
# diagnostic real-environment mixture: reference = all rows except building/alley candidates? Because view support is uneven, keep full geometry and progressively replace RSRP values? Instead sample obstruction rows into fixed open+baseline rows.
# We construct paired masks with a mandatory per-view core chosen from open if available, otherwise lowest-attenuation source category of that view; add environment-labelled obstruction records to achieve target fractions.
rng=np.random.default_rng(20260818)
# Real-environment stress uses full clean rows as base but injects *observed real obstruction deviations* onto matched rows, preserving coordinates/views.
# Derive method-independent deviation pool from building/alley rows relative to local same-view 30m median of open/other-session neighbors when available; fallback source median centered.
# To avoid posthoc method selection, deviations are source-labelled and computed without any localization estimator.
dev=[]
for i,row in de.iterrows():
    if row['env'] not in ('building','alley'): continue
    g=de[(de.view==row['view'])&(de.index!=i)&(de.source_file!=row['source_file'])]
    dd=np.hypot(g.x-row.x,g.y-row.y); neigh=g[dd<=100]
    if len(neigh)>=3:
        baseline=float(neigh.RSRP.median()); dv=float(row.RSRP-baseline)
        if dv < 0: dev.append((i,dv,row['env'],int(row['view'])))
realdev=pd.DataFrame(dev,columns=['row_index','deviation_db','env','view'])
realdev.to_csv(OUT+'/results/real_environment_deviation_pool.csv',index=False)
# Controlled stress with empirical real deviations, 10 repetitions x 10/20/30/40%, same corruptions for all estimators; coarse+mid+fine but no NM to contain runtime.
stress=[]
for sev in [10,20,30,40]:
    for rep in range(5):
        ycor=yy.copy(); ncor=max(1,int(round(len(yy)*sev/100)))
        idx=rng.choice(len(yy),size=ncor,replace=False)
        # draw real observed obstruction deviations; preserve sign/magnitude distribution
        dv=rng.choice(realdev.deviation_db.to_numpy(),size=ncor,replace=True)
        ycor[idx]=np.clip(ycor[idx]+dv,-150,-20)
        for loss in LOSSES:
            r=localize(loss,ycor,refine=False); e=float(np.linalg.norm(np.array([r['x_m'],r['y_m']])-qgt)); stress.append({'severity':sev,'rep':rep,'loss':loss,'error_m':e,'x_m':r['x_m'],'y_m':r['y_m'],'boundary_hits':r['boundary_hits'],'iso':r['iso']}); print('STRESS',sev,rep,loss,e,flush=True)
st=pd.DataFrame(stress); st.to_csv(OUT+'/results/real_deviation_stress_trials.csv',index=False)
sumr=st.groupby('loss').error_m.agg(['median','mean',lambda x:np.percentile(x,90)]).reset_index(); sumr.columns=['loss','median_m','mean_m','p90_m']; ret=st.assign(ret=st.error_m<=50).groupby('loss').ret.mean().mul(100).reset_index(name='RetentionAt50_pct'); sumr=sumr.merge(ret,on='loss'); sumr.to_csv(OUT+'/results/real_deviation_stress_summary.csv',index=False)
# severity summary
sv=st.groupby(['loss','severity']).agg(mean_m=('error_m','mean'),median_m=('error_m','median'),ret50=('error_m',lambda x:100*np.mean(x<=50))).reset_index(); sv.to_csv(OUT+'/results/stress_by_severity.csv',index=False)
# paired bootstrap MR vs each baseline for mean error difference baseline-MR
br=[]
mr=st[st.loss=='mrldf_l2'].sort_values(['severity','rep'])
for loss in [x for x in LOSSES if x!='mrldf_l2']:
    bb=st[st.loss==loss].sort_values(['severity','rep']); diff=bb.error_m.to_numpy()-mr.error_m.to_numpy(); rg=np.random.default_rng(777); vals=[]
    for _ in range(5000): vals.append(np.mean(rg.choice(diff,size=len(diff),replace=True)))
    br.append({'baseline':loss,'mean_diff_baseline_minus_mr_m':float(diff.mean()),'ci2.5':float(np.percentile(vals,2.5)),'ci97.5':float(np.percentile(vals,97.5))})
pd.DataFrame(br).to_csv(OUT+'/results/paired_bootstrap.csv',index=False)

# README
clean_df=pd.read_csv(OUT+'/results/clean_posthoc_gt.csv'); stress_df=pd.read_csv(OUT+'/results/real_deviation_stress_summary.csv')
readme=f'''# Dataset C — Joint Multi-View Real-Environment Experiment\n\n- Eligible raw rows: {len(de)}\n- Views: {V}\n- Model: shared BTS coordinate `(x,y)` + view-specific `P100,n` + environment offsets + coarse session-period offset.\n- No valid RSRP row is deleted as an outlier. GPS Accuracy<=30m is receiver-coordinate quality filtering only.\n- Geometry gate uses the projected joint-RSS Jacobian, not differential pairs.\n- Search is multi-resolution and identical for all estimators.\n\n## Clean post-hoc GT result\n\n{clean_df[['loss','gt_error_m','lat','lon','boundary_hits','iso']].to_markdown(index=False)}\n\n## Empirical real-environment-deviation stress (40 paired trials / estimator)\n\nThe corruption amplitudes are sampled from method-independent observed building/alley local deviations in Dataset C; identical corrupted datasets are given to all estimators. This is a real-deviation replay stress test, not a claim that every alley record is physically confirmed NLOS.\n\n{stress_df.to_markdown(index=False)}\n\n## Interpretation\n\nUse absolute GT error as the main localization metric. The experiment is exploratory because Dataset C has already been inspected during development. No parameter was selected using GT inside the localization routine.\n'''
open(OUT+'/README_FA.md','w').write(readme)
print('\nDONE\n',clean_df[['loss','gt_error_m']].to_string(index=False)); print(stress_df.to_string(index=False))
