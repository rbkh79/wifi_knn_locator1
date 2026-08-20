import os, json, math, hashlib, time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize, minimize_scalar

ROOT=Path('/mnt/data/SITE_D_FROZEN_TRANSFER_20260819')
RAW=ROOT/'siteD_raw_no_antenna.csv'
OUT=ROOT/'blind_regimeIII_noantenna'; OUT.mkdir(parents=True,exist_ok=True)
R=6371000.0
PBOUNDS=(-240.,-30.); NBOUNDS=(1.,6.); EBOUNDS=(-30.,10.); SBOUNDS=(-10.,10.)
LAM_MR=.001; LAM_ENV=.002; LAM_SESS=.01
HDELTA=3.; CF=8.; SF=3.; ALPHA=.25
LOSSES=['mrldf_l2','l2','huber','softl1','cauchy','smr']
GAMMA_ISO=.03; MIN_VIEW_CELLS=8

raw=pd.read_csv(RAW)
for c in ['Accuracy','RSRP','SignalStrength','Latitude','Longitude','MNC','ENodeBID','PCI','EARFCN','LocalCellID']:
    raw[c]=pd.to_numeric(raw[c],errors='coerce')
raw['RSRP_use']=raw['RSRP'].where(raw['RSRP'].notna(),raw['SignalStrength'])
ded=['source_file','Timestamp','Latitude','Longitude','MNC','CellID','ENodeBID','LocalCellID','PCI','EARFCN','RSRP_use']
raw=raw.drop_duplicates(subset=ded).reset_index(drop=True)
valid=raw[(raw.Accuracy<=30)&raw.RSRP_use.between(-150,-20)&raw.Latitude.notna()&raw.Longitude.notna()&(raw.MNC==35)].copy()
target_eNB=int(valid.ENodeBID.value_counts().index[0])
d=valid[valid.ENodeBID==target_eNB].copy()
lat0=float(d.Latitude.median()); lon0=float(d.Longitude.median())
d['x']=np.deg2rad(d.Longitude-lon0)*R*np.cos(np.deg2rad(lat0)); d['y']=np.deg2rad(d.Latitude-lat0)*R
d['gx']=np.floor(d.x/10).astype(int); d['gy']=np.floor(d.y/10).astype(int)
grp=['MNC','ENodeBID','PCI','EARFCN','LocalCellID']
keys=[]
for k,g in d.groupby(grp):
    if g[['gx','gy']].drop_duplicates().shape[0]>=MIN_VIEW_CELLS: keys.append(k)
keys=sorted(keys)
mask=np.zeros(len(d),bool)
for k in keys:
    m=np.ones(len(d),bool)
    for c,v in zip(grp,k): m &= (d[c].to_numpy()==v)
    mask |= m
de=d.loc[mask].copy().reset_index(drop=True)
if len(keys)<2: raise RuntimeError('INELIGIBLE Regime III: fewer than two supported views')
k2v={k:i for i,k in enumerate(keys)}
de['view']=[k2v[tuple(r[c] for c in grp)] for _,r in de.iterrows()]
V=len(keys)

def env_label(s):
    s=str(s)
    if 'پشت ساختمان' in s:return 'building'
    if 'کوچه' in s:return 'alley'
    return 'open'
de['env']=de.source_file.map(env_label)
ts=pd.to_datetime(de.Timestamp,utc=True,errors='coerce'); de['period']=(ts.dt.hour>=10).astype(int)
# Same frozen GPS weighting as Site C
de['w']=1/(1+(de.Accuracy/15.)**2); de['w']/=de.w.mean()
P=de[['x','y']].to_numpy(float); yy=de.RSRP_use.to_numpy(float); w=de.w.to_numpy(float); view=de.view.to_numpy(int)
eb=(de.env=='building').to_numpy(float); ea=(de.env=='alley').to_numpy(float); per=de.period.to_numpy(float)
ENV1=2*V; ENV2=2*V+1; SESS=2*V+2; PDIM=2*V+3

def design(q):
    v=P-q[None,:];dist=np.maximum(np.linalg.norm(v,axis=1),1.0);z=-10*np.log10(dist/100.)
    cols=[]
    for j in range(V):
        m=(view==j).astype(float);cols += [m,m*z]
    cols += [eb,ea,per]
    return np.column_stack(cols),dist,z

def iso(q):
    X,dist,_=design(q);vb=q[None,:]-P;J=-(20/math.log(10))*vb/(dist[:,None]**2)
    sw=np.sqrt(w);Xw=X*sw[:,None];Jw=J*sw[:,None];B=np.linalg.lstsq(Xw,Jw,rcond=1e-8)[0];Jr=Jw-Xw@B
    ev=np.linalg.eigvalsh((Jr.T@Jr)/len(Jr));return float(ev[0]/max(ev.sum(),1e-15))

def weights(e,loss):
    a=np.abs(e);eps=1e-9
    if loss=='l2':return np.ones_like(e)
    if loss=='huber':return np.where(a<=HDELTA,1,HDELTA/np.maximum(a,eps))
    if loss=='softl1':return 1/np.sqrt(1+(e/SF)**2)
    if loss=='cauchy':return 1/(1+(e/CF)**2)
    if loss=='smr':
        z=ALPHA*e;o=np.ones_like(e);m=np.abs(z)>1e-7;o[m]=np.tanh(z[m])/z[m];return np.maximum(o,1e-5)
    raise ValueError(loss)

def rho_mean(e,loss,ww):
    a=np.abs(e)
    if loss=='l2':r=.5*e*e
    elif loss=='huber':r=np.where(a<=HDELTA,.5*e*e,HDELTA*(a-.5*HDELTA))
    elif loss=='softl1':r=SF**2*(np.sqrt(1+(e/SF)**2)-1)
    elif loss=='cauchy':r=.5*CF**2*np.log1p((e/CF)**2)
    elif loss=='smr':
        z=ALPHA*e;r=(np.logaddexp(z,-z)-math.log(2))/(ALPHA**2)
    return float(np.sum(ww*r)/np.sum(ww))

def wmedabs(e,ww):
    a=np.abs(e);idx=np.argsort(a);a=a[idx];ww=ww[idx];c=np.cumsum(ww)
    return float(a[np.searchsorted(c,.5*c[-1])])

def ridge_matrix(p):
    M=np.zeros((p,p));M[ENV1,ENV1]=LAM_ENV;M[ENV2,ENV2]=LAM_ENV;M[SESS,SESS]=LAM_SESS;return M

def clipb(b):
    b=b.copy()
    for j in range(V):b[2*j]=np.clip(b[2*j],*PBOUNDS);b[2*j+1]=np.clip(b[2*j+1],*NBOUNDS)
    b[ENV1]=np.clip(b[ENV1],*EBOUNDS);b[ENV2]=np.clip(b[ENV2],*EBOUNDS);b[SESS]=np.clip(b[SESS],*SBOUNDS)
    return b

def init_ls(q,yv=yy):
    X,_,_=design(q);sw=np.sqrt(w);Xw=X*sw[:,None];Rm=ridge_matrix(X.shape[1])
    b=np.linalg.solve(Xw.T@Xw+Rm+1e-6*np.eye(X.shape[1]),Xw.T@(yv*sw));return clipb(b)

def fit_smooth(q,loss,yv=yy,it=22):
    X,_,_=design(q);b=init_ls(q,yv);Rm=ridge_matrix(X.shape[1])
    for _ in range(it):
        e=X@b-yv;wr=w*weights(e,loss);sw=np.sqrt(wr);Xw=X*sw[:,None]
        nb=np.linalg.solve(Xw.T@Xw+Rm+1e-6*np.eye(X.shape[1]),Xw.T@(yv*sw));nb=clipb(nb)
        if np.linalg.norm(nb-b)<1e-5:b=nb;break
        b=nb
    e=X@b-yv;obj=rho_mean(e,loss,w)+LAM_ENV*(b[ENV1]**2+b[ENV2]**2)+LAM_SESS*b[SESS]**2
    bh=sum(int(b[2*j+1]<=1.001 or b[2*j+1]>=5.999) for j in range(V));return obj,bh,b

def mr_score(b,q,yv=yy):
    X,_,_=design(q);e=X@b-yv;meds=[]
    for j in range(V):
        m=view==j
        if m.sum()>=3:meds.append(wmedabs(e[m],w[m]))
    return float(np.mean(meds)+LAM_MR*sum((b[2*j]+80)**2+(b[2*j+1]-2)**2 for j in range(V))+LAM_ENV*(b[ENV1]**2+b[ENV2]**2)+LAM_SESS*b[SESS]**2)

def fit_mr(q,yv=yy,cycles=5):
    b=init_ls(q,yv);X,_,_=design(q)
    for _ in range(cycles):
        shared=X[:,ENV1:PDIM]@b[ENV1:PDIM]
        for j in range(V):
            m=view==j
            if m.sum()<3:continue
            Z=X[m,2*j:2*j+2];target=yv[m]-shared[m];wj=w[m]
            def f(t):return wmedabs(Z@t-target,wj)+LAM_MR*((t[0]+80)**2+(t[1]-2)**2)
            rr=minimize(f,b[2*j:2*j+2],method='Powell',bounds=[PBOUNDS,NBOUNDS],options={'maxiter':35,'maxfev':250,'xtol':1e-4,'ftol':1e-6})
            b[2*j:2*j+2]=rr.x
        for idx,bnd in [(ENV1,EBOUNDS),(ENV2,EBOUNDS),(SESS,SBOUNDS)]:
            def fs(t):bb=b.copy();bb[idx]=t;return mr_score(bb,q,yv)
            rr=minimize_scalar(fs,bounds=bnd,method='bounded',options={'xatol':1e-3,'maxiter':45});b[idx]=rr.x
    b=clipb(b);obj=mr_score(b,q,yv);bh=sum(int(b[2*j+1]<=1.001 or b[2*j+1]>=5.999) for j in range(V));return obj,bh,b

def fit(q,loss,yv=yy,full=False):return fit_mr(q,yv,7 if full else 4) if loss=='mrldf_l2' else fit_smooth(q,loss,yv,35 if full else 18)

def make_stage(centers,spacing,radius):
    s=set();offs=np.arange(-radius,radius+.01,spacing)
    for c in centers:
        for dx in offs:
            for dy in offs:s.add((round(c[0]+dx,6),round(c[1]+dy,6)))
    return np.array(sorted(s),float)

def eval_grid(G,loss,yv=yy):
    rec=[]
    for q in G:
        ii=iso(q)
        if ii<GAMMA_ISO:continue
        o,bh,b=fit(q,loss,yv,False);rec.append((bh,o,q.copy(),b,ii))
    return sorted(rec,key=lambda t:(t[0],t[1]))

def localize(loss,yv=yy,refine=True):
    span=max(np.ptp(P[:,0]),np.ptp(P[:,1]));margin=max(100.,.5*span)
    xs=np.arange(math.floor((P[:,0].min()-margin)/100)*100,math.ceil((P[:,0].max()+margin)/100)*100+1,100)
    ys=np.arange(math.floor((P[:,1].min()-margin)/100)*100,math.ceil((P[:,1].max()+margin)/100)*100+1,100)
    r0=eval_grid(np.array([(x,y) for y in ys for x in xs],float),loss,yv)
    if not r0:raise RuntimeError('INELIGIBLE Regime III: no coarse candidate passes isotropy')
    r1=eval_grid(make_stage([z[2] for z in r0[:3]],25,50),loss,yv)
    if not r1:raise RuntimeError('INELIGIBLE Regime III at 25m stage')
    r2=eval_grid(make_stage([z[2] for z in r1[:3]],5,10),loss,yv)
    if not r2:raise RuntimeError('INELIGIBLE Regime III at 5m stage')
    q=r2[0][2].copy()
    if refine:
        center=q.copy();lo=center-10;hi=center+10;cache={}
        def fo(t):
            qq=np.clip(t,lo,hi)
            if iso(qq)<GAMMA_ISO:return 1e5
            key=tuple(np.round(qq,3))
            if key not in cache:
                o,bh,b=fit(qq,loss,yv,False);cache[key]=(o,bh)
            o,bh=cache[key];return o+1000*bh
        rr=minimize(fo,center,method='Nelder-Mead',options={'maxiter':35,'maxfev':60,'xatol':.35,'fatol':1e-5});q=np.clip(rr.x,lo,hi)
    o,bh,b=fit(q,loss,yv,True);return {'loss':loss,'x_m':float(q[0]),'y_m':float(q[1]),'obj':float(o),'boundary_hits':int(bh),'iso':float(iso(q)),'beta':b.tolist(),'n0':len(r0),'n1':len(r1),'n2':len(r2)}

def latlon(q):
    lat=lat0+math.degrees(q[1]/R);lon=lon0+math.degrees(q[0]/(R*math.cos(math.radians(lat0))));return lat,lon

protocol={'site':'D','selected_regime':'III_joint_multiview','selection_reason':'Regime I failed source-fold support; Regime II failed frozen three-sector geometry gate; Regime III evaluated next per frozen hierarchy','target_eNB':target_eNB,'views':[list(map(int,k)) for k in keys],'view_10m_cells':[int(de.loc[de.view==j,['gx','gy']].drop_duplicates().shape[0]) for j in range(V)],'n_rows':int(len(de)),'accuracy_filter_m':30,'environment_labels':{'building':'filename contains پشت ساختمان','alley':'filename contains کوچه','open':'all other eligible filenames'},'session_offset':'UTC hour>=10','gps_weight':'1/(1+(Accuracy/15)^2), normalized','projected_geometry':'isotropy lambda_min/trace >=0.03','search':'100m coarse top3 -> 25m around top3 -> 5m around top3 -> local NM','losses':LOSSES,'MR_lambda':LAM_MR,'env_ridge':LAM_ENV,'session_ridge':LAM_SESS,'P100_bounds':PBOUNDS,'n_bounds':NBOUNDS,'GT_used_in_execution':False}
json.dump(protocol,open(OUT/'FROZEN_SITE_D_REGIMEIII_PROTOCOL.json','w'),ensure_ascii=False,indent=2)
de.to_csv(OUT/'eligible_rows.csv',index=False)
rows=[];pars=[]
for loss in LOSSES:
    t=time.time();r=localize(loss);q=np.array([r['x_m'],r['y_m']]);lat,lon=latlon(q);r['runtime_s']=time.time()-t;r['lat']=lat;r['lon']=lon;rows.append(r)
    b=np.array(r['beta'])
    for j,k in enumerate(keys):pars.append({'loss':loss,'view':j,'MNC':k[0],'ENodeBID':k[1],'PCI':k[2],'EARFCN':k[3],'LocalCellID':k[4],'P100':float(b[2*j]),'n':float(b[2*j+1]),'env_building_db':float(b[ENV1]),'env_alley_db':float(b[ENV2]),'session_offset_db':float(b[SESS])})
    print('DONE',loss,lat,lon,'boundary',r['boundary_hits'],'iso',r['iso'],flush=True)
blind=pd.DataFrame([{k:v for k,v in r.items() if k!='beta'} for r in rows]);blind.to_csv(OUT/'blind_localization_results.csv',index=False);pd.DataFrame(pars).to_csv(OUT/'blind_propagation_params.csv',index=False)
payload=blind[['loss','x_m','y_m','lat','lon','boundary_hits','iso']].to_csv(index=False).encode();h=hashlib.sha256(payload).hexdigest();open(OUT/'BLIND_COORDINATE_SHA256.txt','w').write(h+'\n');open(OUT/'STATUS.txt','w').write('BLIND_LOCALIZATION_COMPLETE\nSHA256='+h+'\n')
print('\nBLIND RESULTS\n',blind[['loss','lat','lon','boundary_hits','iso','obj']].to_string(index=False));print('SHA256',h)
