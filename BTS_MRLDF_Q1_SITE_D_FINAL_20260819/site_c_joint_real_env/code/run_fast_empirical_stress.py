import pandas as pd, numpy as np, math, json, time, os
from scipy.optimize import minimize, minimize_scalar

DATA='/mnt/data/dataset_c1_combined_raw.csv'
OUT='/mnt/data/DATASET_C_JOINT_REAL_ENV_20260818'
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

# Fixed common basin-bank stress diagnostic using empirical negative deviations
clean=pd.read_csv(OUT+'/results/blind_clean_coordinates.csv')
centers=clean[['x_m','y_m']].to_numpy(float)
# common bank: 25-m lattice within +/-50m of every clean estimator basin
S=set()
for c in centers:
    for dx in [-50,-25,0,25,50]:
        for dy in [-50,-25,0,25,50]:
            q=(round(float(c[0]+dx),6),round(float(c[1]+dy),6))
            if iso(np.array(q))>=GAMMA_ISO: S.add(q)
G=np.array(sorted(S),float)
# empirical negative deviation pool: field-labelled building/alley, same-view other-source local median within 100m
dev=[]
for i,row in de.iterrows():
    if row['env'] not in ('building','alley'): continue
    g=de[(de.view==row['view'])&(de.index!=i)&(de.source_file!=row['source_file'])]
    dd=np.hypot(g.x-row.x,g.y-row.y); neigh=g[dd<=100]
    if len(neigh)>=3:
        dv=float(row.RSRP-neigh.RSRP.median())
        if dv<0: dev.append(dv)
dev=np.array(dev,float)
print('bank',len(G),'devpool',len(dev),'median',np.median(dev),flush=True)

def fit_fast(q,loss,yv):
    if loss=='mrldf_l2': return fit_mr(q,yv,None,cycles=2)
    return fit_smooth(q,loss,yv,None,it=12)

def loc_bank(loss,yv):
    best=None
    for q in G:
        o,bh,b=fit_fast(q,loss,yv)
        z=(bh,o,q.copy())
        if best is None or (z[0],z[1])<(best[0],best[1]): best=z
    return best[2],best[0],best[1]

rng=np.random.default_rng(20260818)
rows=[]
for sev in [10,20,30,40]:
    ycor=yy.copy(); ncor=int(round(len(yy)*sev/100)); idx=rng.choice(len(yy),ncor,replace=False); dv=rng.choice(dev,ncor,replace=True); ycor[idx]=np.clip(ycor[idx]+dv,-150,-20)
    for loss in LOSSES:
        t=time.time(); q,bh,o=loc_bank(loss,ycor); err=float(np.linalg.norm(q-qgt)); rows.append({'severity':sev,'loss':loss,'error_m':err,'x_m':q[0],'y_m':q[1],'boundary_hits':bh,'obj':o,'runtime_s':time.time()-t}); print(sev,loss,err,flush=True)
r=pd.DataFrame(rows); r.to_csv(OUT+'/results/empirical_negative_fixed_bank_stress.csv',index=False)
print(r.pivot(index='severity',columns='loss',values='error_m').to_string())
