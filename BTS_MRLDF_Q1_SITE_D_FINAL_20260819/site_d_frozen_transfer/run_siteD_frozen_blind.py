import os, json, math, hashlib, csv, time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize, minimize_scalar

ROOT=Path('/mnt/data/SITE_D_FROZEN_TRANSFER_20260819')
RAW=ROOT/'siteD_raw_combined.csv'
OUT=ROOT/'blind'
OUT.mkdir(parents=True,exist_ok=True)
R=6371000.0
PBOUNDS=(-240.,-30.); NBOUNDS=(1.,6.)
LAM_MR=.001
HDELTA=3.; CF=8.; SF=3.; ALPHA=.25
LOSSES=['mrldf_l2','l2','huber','softl1','cauchy','smr']
GAMMA_ISO=.03
TRUST=37.5
MIN_VIEW_CELLS=8

# ---------- Frozen pre-GT preparation ----------
raw=pd.read_csv(RAW)
for c in ['Latitude','Longitude','Accuracy','MCC','MNC','CellID','ENodeBID','LocalCellID','PCI','EARFCN','RSRP','SignalStrength']:
    raw[c]=pd.to_numeric(raw[c],errors='coerce')
raw['RSRP_use']=raw['RSRP'].where(raw['RSRP'].notna(),raw['SignalStrength'])
ded=['source_file','Timestamp','Latitude','Longitude','MNC','CellID','ENodeBID','LocalCellID','PCI','EARFCN','RSRP_use']
raw=raw.drop_duplicates(subset=ded).reset_index(drop=True)
valid=raw[(raw.Accuracy<=30)&raw.RSRP_use.between(-150,-20)&raw.Latitude.notna()&raw.Longitude.notna()].copy()
valid=valid[valid.MNC==35].copy()
# Target selection is metadata-only: dominant MNC35 eNB in the Site-D archive.
target_eNB=int(valid.ENodeBID.value_counts().index[0])
d=valid[valid.ENodeBID==target_eNB].copy()
lat0=float(d.Latitude.median()); lon0=float(d.Longitude.median())
d['x']=np.deg2rad(d.Longitude-lon0)*R*np.cos(np.deg2rad(lat0)); d['y']=np.deg2rad(d.Latitude-lat0)*R
d['gx']=np.floor(d.x/10).astype(int); d['gy']=np.floor(d.y/10).astype(int)
d['sector_id']=(d.LocalCellID.astype(int)%10).astype(int)
d=d[d.sector_id.isin([1,2,3])].copy()

# All sector IDs may contribute categorical geometry, including sparse sectors.
sector_cells=d.groupby(['sector_id','gx','gy'],as_index=False).agg(x=('x','median'),y=('y','median'),nraw=('RSRP_use','size'))
sector_support=sector_cells.groupby('sector_id').size().to_dict()
dominant_sector=max(sector_support,key=sector_support.get)

# Propagation views must have >=8 independent 10-m cells, exactly as frozen Site-A rule.
grp=['MNC','ENodeBID','PCI','EARFCN','LocalCellID']
keys=[]
for k,g in d.groupby(grp):
    if g[['gx','gy']].drop_duplicates().shape[0]>=MIN_VIEW_CELLS:
        keys.append(k)
keys=sorted(keys)
if len(keys)<1:
    raise RuntimeError('INELIGIBLE: no supported propagation view')
mask=np.zeros(len(d),dtype=bool)
for k in keys:
    mm=np.ones(len(d),dtype=bool)
    for c,v in zip(grp,k): mm &= (d[c].to_numpy()==v)
    mask |= mm
de=d.loc[mask].copy().reset_index(drop=True)
k2v={k:i for i,k in enumerate(keys)}
de['view']=[k2v[tuple(r[c] for c in grp)] for _,r in de.iterrows()]
V=len(keys)

# Spatial balancing and GPS-quality weighting.
gpsw=1/(1+(de.Accuracy.to_numpy(float)/15.)**2)
cellcount=de.groupby(['view','gx','gy'])['view'].transform('size').to_numpy(float)
de['w_raw']=gpsw/cellcount
de['w']=de.w_raw/de.w_raw.mean()
Praw=de[['x','y']].to_numpy(float); yraw=de.RSRP_use.to_numpy(float); wraw=de.w.to_numpy(float); viewraw=de.view.to_numpy(int)
cell=de.groupby(['view','gx','gy'],as_index=False).agg(x=('x','median'),y=('y','median'),RSRP_use=('RSRP_use','median'),Accuracy=('Accuracy','median'),nraw=('RSRP_use','size'))
Pcell=cell[['x','y']].to_numpy(float); ycell=cell.RSRP_use.to_numpy(float); wcell=1/(1+(cell.Accuracy.to_numpy(float)/15.)**2); wcell/=wcell.mean(); viewcell=cell.view.to_numpy(int)

# ---------- Frozen geometry ----------
def _circsep(a,b): return abs((a-b+180.0)%360.0-180.0)
def sector_geom(q):
    mus={};conc={}
    for sid,g in sector_cells.groupby('sector_id'):
        th=np.arctan2(g.y.to_numpy(float)-q[1],g.x.to_numpy(float)-q[0]); z=np.mean(np.exp(1j*th))
        mus[int(sid)]=float((np.degrees(np.angle(z))+360)%360); conc[int(sid)]=float(abs(z))
    if len(mus)<3:return False,0.0,0.0,mus,conc
    ids=sorted(mus);seps=[]
    for i in range(len(ids)):
        for j in range(i+1,len(ids)):seps.append(_circsep(mus[ids[i]],mus[ids[j]]))
    minsep=float(min(seps));rdom=float(conc.get(int(dominant_sector),0.0))
    return (rdom>=.50 and minsep>=60.0),rdom,minsep,mus,conc

def sector_score(q):
    mus={};conc={}
    for sid,g in sector_cells.groupby('sector_id'):
        th=np.arctan2(g.y.to_numpy(float)-q[1],g.x.to_numpy(float)-q[0]);z=np.mean(np.exp(1j*th))
        mus[int(sid)]=float((np.degrees(np.angle(z))+360)%360);conc[int(sid)]=float(abs(z))
    if len(mus)<3:return 99.0
    ang=sorted(mus.values());gaps=np.diff(ang+[ang[0]+360])
    return float(np.std(gaps)/120.0+(1.0-conc[int(dominant_sector)]))

def make_stage(centers,spacing,radius):
    S=set();offs=np.arange(-radius,radius+.001,spacing)
    for c in centers:
        for dx in offs:
            for dy in offs:S.add((round(c[0]+dx,6),round(c[1]+dy,6)))
    return np.array(sorted(S),float)

def sig_basin():
    PP=sector_cells[['x','y']].to_numpy(float)
    xs=np.arange(math.floor((PP[:,0].min()-150)/100)*100,math.ceil((PP[:,0].max()+150)/100)*100+1,100)
    ys=np.arange(math.floor((PP[:,1].min()-150)/100)*100,math.ceil((PP[:,1].max()+150)/100)*100+1,100)
    r0=sorted([(sector_score(q),q.copy()) for q in np.array([(x,y) for y in ys for x in xs],float)],key=lambda z:z[0])
    r1=sorted([(sector_score(q),q.copy()) for q in make_stage([z[1] for z in r0[:3]],25,50)],key=lambda z:z[0])
    r2=sorted([(sector_score(q),q.copy()) for q in make_stage([z[1] for z in r1[:3]],5,10)],key=lambda z:z[0])
    q0=r2[0][1]
    rr=minimize(lambda t:sector_score(t),q0,method='Nelder-Mead',options={'maxiter':100,'xatol':.1,'fatol':1e-7})
    return rr.x,float(sector_score(rr.x))

QSEC,SSEC=sig_basin()
ok_qsec,rdom_qsec,minsep_qsec,mus_qsec,conc_qsec=sector_geom(QSEC)

# ---------- Frozen RSS model ----------
def arrays(rep):
    return (Pcell,ycell,wcell,viewcell) if rep=='cell' else (Praw,yraw,wraw,viewraw)

def design(q,rep='cell'):
    PP,YY,WW,VV=arrays(rep);dist=np.maximum(np.linalg.norm(PP-q[None,:],axis=1),1.0);z=-10*np.log10(dist/100.)
    cols=[]
    for j in range(V):
        m=(VV==j).astype(float); cols += [m,m*z]
    return np.column_stack(cols),dist,z

def clipb(b):
    b=b.copy()
    for j in range(V):
        b[2*j]=np.clip(b[2*j],*PBOUNDS);b[2*j+1]=np.clip(b[2*j+1],*NBOUNDS)
    return b

def iso(q,rep='cell'):
    PP,YY,WW,VV=arrays(rep);X,dist,_=design(q,rep);vb=q[None,:]-PP;J=-(20/math.log(10))*vb/(dist[:,None]**2)
    sw=np.sqrt(WW);Xw=X*sw[:,None];Jw=J*sw[:,None];B=np.linalg.lstsq(Xw,Jw,rcond=1e-8)[0];Jr=Jw-Xw@B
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
    a=np.abs(e);ii=np.argsort(a);a=a[ii];ww=ww[ii];cs=np.cumsum(ww)
    return float(a[np.searchsorted(cs,.5*cs[-1])])

def init_ls(q,rep='cell',yv=None):
    PP,YY,WW,VV=arrays(rep);yv=YY if yv is None else yv;X,_,_=design(q,rep);sw=np.sqrt(WW);Xw=X*sw[:,None]
    b=np.linalg.solve(Xw.T@Xw+1e-6*np.eye(X.shape[1]),Xw.T@(yv*sw));return clipb(b)

def fit_smooth(q,loss,rep='cell',yv=None,it=16):
    PP,YY,WW,VV=arrays(rep);yv=YY if yv is None else yv;X,_,_=design(q,rep);b=init_ls(q,rep,yv)
    for _ in range(it):
        e=X@b-yv;wr=WW*weights(e,loss);sw=np.sqrt(wr);Xw=X*sw[:,None]
        nb=np.linalg.solve(Xw.T@Xw+1e-6*np.eye(X.shape[1]),Xw.T@(yv*sw));nb=clipb(nb)
        if np.linalg.norm(nb-b)<1e-5:b=nb;break
        b=nb
    e=X@b-yv;obj=rho_mean(e,loss,WW);bh=sum(int(b[2*j+1]<=1.001 or b[2*j+1]>=5.999) for j in range(V))
    return obj,bh,b

def mr_score(b,q,rep='cell',yv=None):
    PP,YY,WW,VV=arrays(rep);yv=YY if yv is None else yv;X,_,_=design(q,rep);e=X@b-yv;meds=[]
    for j in range(V):
        m=VV==j
        if m.sum()>=3:meds.append(wmedabs(e[m],WW[m]))
    reg=LAM_MR*sum((b[2*j]+80)**2+(b[2*j+1]-2)**2 for j in range(V))
    return float(np.mean(meds)+reg)

def fit_mr(q,rep='cell',yv=None,cycles=3):
    PP,YY,WW,VV=arrays(rep);yv=YY if yv is None else yv;b=init_ls(q,rep,yv);X,_,_=design(q,rep)
    for _ in range(cycles):
        for j in range(V):
            m=VV==j
            if m.sum()<3:continue
            Z=X[m,2*j:2*j+2];target=yv[m];ww=WW[m]
            def f(t):return wmedabs(Z@t-target,ww)+LAM_MR*((t[0]+80)**2+(t[1]-2)**2)
            best=None
            for st in [b[2*j:2*j+2],[-80,2]]:
                rr=minimize(f,st,method='Powell',bounds=[PBOUNDS,NBOUNDS],options={'maxiter':18,'maxfev':120,'xtol':4e-4,'ftol':2e-6})
                cand=(f(rr.x),rr.x)
                if best is None or cand[0]<best[0]:best=cand
            b[2*j:2*j+2]=best[1]
    b=clipb(b);obj=mr_score(b,q,rep,yv);bh=sum(int(b[2*j+1]<=1.001 or b[2*j+1]>=5.999) for j in range(V))
    return obj,bh,b

def fit(q,loss,rep='cell',yv=None,full=False):
    return fit_mr(q,rep,yv,5 if full else 2) if loss=='mrldf_l2' else fit_smooth(q,loss,rep,yv,24 if full else 12)

def common_evidence(q,b,rep='cell',yv=None):
    PP,YY,WW,VV=arrays(rep);yv=YY if yv is None else yv;X,_,_=design(q,rep);e=X@b-yv;meds=[]
    for j in range(V):
        m=VV==j
        if m.sum()>=3:meds.append(wmedabs(e[m],WW[m]))
    return float(np.mean(meds))

def basin_grid(sp=5.0):
    offs=np.arange(-TRUST,TRUST+1e-9,sp);return np.array([(QSEC[0]+dx,QSEC[1]+dy) for dx in offs for dy in offs],float)
G=basin_grid(5.0)

def localize_own(loss):
    rec=[]
    for q in G:
        if iso(q,'cell')<GAMMA_ISO:continue
        o,bh,b=fit(q,loss,'cell',None,False);rec.append((bh,o,q.copy(),b))
    if not rec:raise RuntimeError('INELIGIBLE: no candidate passes projected isotropy gate')
    rec.sort(key=lambda z:(z[0],z[1]));q=rec[0][2].copy();lo=QSEC-TRUST;hi=QSEC+TRUST
    def fo(t):
        qq=np.clip(t,lo,hi)
        if iso(qq,'raw')<GAMMA_ISO:return 1e6
        o,bh,b=fit(qq,loss,'raw',None,False);return o+1000*bh
    rr=minimize(fo,q,method='Nelder-Mead',options={'maxiter':45,'maxfev':75,'xatol':.25,'fatol':1e-5})
    q=np.clip(rr.x,lo,hi);o,bh,b=fit(q,loss,'raw',None,True);M=common_evidence(q,b,'raw',None)
    return {'loss':loss,'x_m':float(q[0]),'y_m':float(q[1]),'fit_obj':float(o),'MedAE_evidence':float(M),'boundary_hits':int(bh),'iso':float(iso(q,'raw')),'beta':b.tolist()}

def latlon(q):
    lat=lat0+math.degrees(q[1]/R);lon=lon0+math.degrees(q[0]/(R*math.cos(math.radians(lat0))));return lat,lon

# ---------- Eligibility record, before any GT ----------
source_sector_support={}
for sf,g in d.groupby('source_file'):
    source_sector_support[str(sf)]={str(int(k)):int(v) for k,v in g.sector_id.value_counts().sort_index().items()}
# Regime-I frozen leave-one-source fold support requires four folds. Here it can be rejected from source/sector support alone.
# A valid differential fold needs both selected sector families in both train and held-out partitions.
sector_counts_by_file={str(sf):set(map(int,g.sector_id.unique())) for sf,g in d.groupby('source_file')}
valid_diff_folds=0
for held,sids_test in sector_counts_by_file.items():
    train=set()
    for sf,sids in sector_counts_by_file.items():
        if sf!=held: train|=sids
    # generic pre-GT rule: any two sector families must coexist in both train and test
    common=train & sids_test
    if len(common)>=2: valid_diff_folds+=1
regime_I_eligible=valid_diff_folds>=4
regime_II_eligible=(not regime_I_eligible) and len(sector_support)>=3 and V>=1 and ok_qsec
selected_regime='II_sector_identity' if regime_II_eligible else ('I_differential' if regime_I_eligible else 'ineligible')

protocol={
    'site':'D',
    'validation_mode':'frozen-protocol new-site transfer; GT excluded from execution',
    'target_selection_rule':'dominant MNC35 eNB after frozen validity filter',
    'target_eNB':target_eNB,
    'branch_hierarchy':['I_differential','II_sector_identity','III_joint_multiview','ineligible'],
    'regime_I_valid_source_folds':int(valid_diff_folds),
    'regime_I_min_folds':4,
    'selected_regime':selected_regime,
    'accuracy_filter_m':30,
    'valid_RSRP_range_dBm':[-150,-20],
    'sector_id_rule':'LocalCellID modulo 10, restricted to {1,2,3}',
    'sector_support_10m_cells':{str(int(k)):int(v) for k,v in sector_support.items()},
    'source_sector_support_rows':source_sector_support,
    'eligible_view_min_cells':MIN_VIEW_CELLS,
    'supported_views':[list(map(float,k)) for k in keys],
    'supported_view_cells':[int(de.loc[de.view==j,['gx','gy']].drop_duplicates().shape[0]) for j in range(V)],
    'raw_target_rows_after_filter':int(len(d)),
    'rss_fit_rows':int(len(de)),
    'proposal_cells':int(len(cell)),
    'sector_basin':{'x_m':float(QSEC[0]),'y_m':float(QSEC[1]),'score':float(SSEC),'gate_ok':bool(ok_qsec),'dominant_concentration':float(rdom_qsec),'min_sector_sep_deg':float(minsep_qsec)},
    'MR_lambda':LAM_MR,
    'P100_bounds':list(PBOUNDS),
    'n_bounds':list(NBOUNDS),
    'projected_isotropy_gamma':GAMMA_ISO,
    'trust_radius_m':TRUST,
    'spatial_balance':'per-view 10m-cell mass + GPS Accuracy weight',
    'GT_used_in_execution':False
}
with open(OUT/'FROZEN_SITE_D_PROTOCOL.json','w') as f: json.dump(protocol,f,indent=2)
if selected_regime!='II_sector_identity':
    with open(OUT/'STATUS.txt','w') as f:f.write('INELIGIBLE under frozen Regime-II transfer\n')
    print(json.dumps(protocol,indent=2)); raise SystemExit(2)

# Save sector/proposal summaries before localization.
sector_cells.to_csv(OUT/'sector_geometry_cells.csv',index=False)
cell.to_csv(OUT/'proposal_cells.csv',index=False)

rows=[];pars=[]
for loss in LOSSES:
    t=time.time();r=localize_own(loss);q=np.array([r['x_m'],r['y_m']]);lat,lon=latlon(q)
    r['runtime_s']=time.time()-t;r['lat']=lat;r['lon']=lon;rows.append(r)
    b=np.array(r['beta'])
    for j,k in enumerate(keys):
        pars.append({'loss':loss,'view':j,'MNC':k[0],'ENodeBID':k[1],'PCI':k[2],'EARFCN':k[3],'LocalCellID':k[4],'P100':float(b[2*j]),'n':float(b[2*j+1])})
    print('DONE',loss,'lat/lon',lat,lon,'boundary',r['boundary_hits'],'iso',r['iso'],flush=True)

blind_df=pd.DataFrame([{k:v for k,v in r.items() if k!='beta'} for r in rows])
blind_df.to_csv(OUT/'blind_localization_results.csv',index=False)
pd.DataFrame(pars).to_csv(OUT/'blind_propagation_params.csv',index=False)
# Save blind coordinate hash before any GT evaluation.
coord_payload=blind_df[['loss','x_m','y_m','lat','lon','boundary_hits','iso']].to_csv(index=False).encode()
h=hashlib.sha256(coord_payload).hexdigest()
with open(OUT/'BLIND_COORDINATE_SHA256.txt','w') as f:f.write(h+'\n')
with open(OUT/'STATUS.txt','w') as f:f.write('BLIND_LOCALIZATION_COMPLETE\nSHA256='+h+'\n')
print('\nBLIND RESULTS\n',blind_df[['loss','lat','lon','boundary_hits','iso','MedAE_evidence']].to_string(index=False))
print('SHA256',h)
