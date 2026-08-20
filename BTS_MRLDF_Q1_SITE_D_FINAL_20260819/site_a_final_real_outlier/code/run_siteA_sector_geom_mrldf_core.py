import pandas as pd, numpy as np, math, os, glob, io, zipfile, json, time
from scipy.optimize import minimize, minimize_scalar

R=6371000.0
GT_LAT=36.3087248; GT_LON=59.5282378
PBOUNDS=(-240.,-30.); NBOUNDS=(1.,6.); EBOUNDS=(-30.,10.); DBOUNDS=(-10.,10.)
LAM_MR=.001; LAM_ENV=.002; LAM_DAY=.01
HDELTA=3.; CF=8.; SF=3.; ALPHA=.25
LOSSES=['mrldf_l2','l2','huber','softl1','cauchy','smr']
GAMMA_ISO=.03
OUT='/mnt/data/SITE_A_SECTOR_GEOM_MRLDF_CORE_20260819'
os.makedirs(OUT+'/results',exist_ok=True); os.makedirs(OUT+'/code',exist_ok=True)

def read_maybe(path):
    df=pd.read_excel(path)
    if len(df.columns)==1 and ',' in str(df.columns[0]):
        txt=str(df.columns[0])+'\n'+'\n'.join(df.iloc[:,0].astype(str).tolist())
        return pd.read_csv(io.StringIO(txt))
    return df

# Build old base + outlier(2), exact-row dedup.
base='/mnt/data/siteA_joint_base'; os.makedirs(base,exist_ok=True)
with zipfile.ZipFile('/mnt/data/dataset(20260818-152546).zip') as z: z.extractall(base)
frames=[]
for f in glob.glob(base+'/*.xlsx'):
    if 'fingerprints' in os.path.basename(f): continue
    q=read_maybe(f); q['source_file']='base_'+os.path.basename(f); frames.append(q)
for f in glob.glob('/mnt/data/new_outlier2/*.xlsx'):
    q=read_maybe(f); q['source_file']='out2_'+os.path.basename(f); frames.append(q)
raw=pd.concat(frames,ignore_index=True,sort=False)
for c in ['Latitude','Longitude','Accuracy','MCC','MNC','CellID','ENodeBID','LocalCellID','PCI','EARFCN','RSRP','SignalStrength']:
    raw[c]=pd.to_numeric(raw.get(c),errors='coerce')
raw['RSRP_use']=raw['RSRP'].where(raw['RSRP'].notna(),raw['SignalStrength'])
ded=[c for c in ['Timestamp','Latitude','Longitude','MNC','CellID','ENodeBID','LocalCellID','PCI','EARFCN','RSRP_use'] if c in raw]
raw=raw.drop_duplicates(subset=ded).reset_index(drop=True)
# Co-sited Site-A operator IDs used in the field campaign.
d=raw[(raw.Accuracy<=30)&raw.RSRP_use.between(-150,-20)&raw.Latitude.notna()&raw.Longitude.notna()].copy()
d=d[(d.MNC==35)&(d.ENodeBID==134620)].copy()
lat0=float(d.Latitude.median()); lon0=float(d.Longitude.median())
d['x']=np.deg2rad(d.Longitude-lon0)*R*np.cos(np.deg2rad(lat0)); d['y']=np.deg2rad(d.Latitude-lat0)*R
d['gx']=np.floor(d.x/10).astype(int); d['gy']=np.floor(d.y/10).astype(int)
grp=['MNC','ENodeBID','PCI','EARFCN','LocalCellID']
keys=[]
for k,g in d.groupby(grp):
    if g[['gx','gy']].drop_duplicates().shape[0]>=8: keys.append(k)
keys=sorted(keys)
mask=np.zeros(len(d),dtype=bool)
for k in keys:
    mm=np.ones(len(d),dtype=bool)
    for c,v in zip(grp,k): mm &= (d[c].to_numpy()==v)
    mask |= mm
de=d.loc[mask].copy().reset_index(drop=True)
k2v={k:i for i,k in enumerate(keys)}
de['view']=[k2v[tuple(r[c] for c in grp)] for _,r in de.iterrows()]
V=len(keys)
# Sector-ID geometry uses ALL valid target-eNB observations, including sparse sector 2/3 records.
# LTE local-cell last digit is the sector family in this campaign (1/2/3). These sparse rows are not fitted for P100,n; they provide categorical angular geometry.
d_all=d.copy(); d_all['sector_id']=(pd.to_numeric(d_all.LocalCellID,errors='coerce')%10).astype('Int64'); d_all=d_all[d_all.sector_id.isin([1,2,3])].copy()
d_all['gx_all']=np.floor(d_all.x/10).astype(int); d_all['gy_all']=np.floor(d_all.y/10).astype(int)
sector_cells=d_all.groupby(['sector_id','gx_all','gy_all'],as_index=False).agg(x=('x','median'),y=('y','median'),nraw=('RSRP_use','size'))
sector_support=sector_cells.groupby('sector_id').size().to_dict(); dominant_sector=max(sector_support,key=sector_support.get)
def _circsep(a,b): return abs((a-b+180.0)%360.0-180.0)
def sector_geom(q):
    mus={}; conc={}
    for sid,g in sector_cells.groupby('sector_id'):
        th=np.arctan2(g.y.to_numpy(float)-q[1],g.x.to_numpy(float)-q[0]); z=np.mean(np.exp(1j*th)); mus[int(sid)]=float((np.degrees(np.angle(z))+360)%360); conc[int(sid)]=float(abs(z))
    if len(mus)<3: return False,0.0,0.0,mus,conc
    ids=sorted(mus); seps=[]
    for ii in range(len(ids)):
        for jj in range(ii+1,len(ids)): seps.append(_circsep(mus[ids[ii]],mus[ids[jj]]))
    minsep=float(min(seps)); rdom=float(conc.get(int(dominant_sector),0.0))
    # GT-free conservative tri-sector gate: dominant-sector bearings must be coherent and sector centroids must remain distinct.
    ok=(rdom>=0.50 and minsep>=60.0)
    return ok,rdom,minsep,mus,conc
# Coarse method-independent environment labels.
def env_label(s):
    s=str(s).lower()
    if any(x in s for x in ['building','library','musque','under home']): return 'structure'
    if 'trees' in s: return 'vegetation'
    return 'open'
de['env']=de.source_file.map(env_label)
ts=pd.to_datetime(de.Timestamp,utc=True,errors='coerce'); de['date']=ts.dt.strftime('%Y-%m-%d').fillna('unknown')
dates=sorted(de.date.unique().tolist()); ref_date=dates[0]; de['env']='open'; day_levels=[]
# GPS uncertainty and spatial-balancing: all rows retained; repeated rows share one 10-m-cell mass.
gpsw=1/(1+(de.Accuracy.to_numpy(float)/15.)**2)
cellcount=de.groupby(['view','gx','gy'])['view'].transform('size').to_numpy(float)
de['w_raw']=gpsw/cellcount
# normalize to mean 1 for numerical scale
de['w']=de.w_raw/de.w_raw.mean()
P=de[['x','y']].to_numpy(float); yy=de.RSRP_use.to_numpy(float); w=de.w.to_numpy(float); view=de.view.to_numpy(int)
env_structure=(de.env=='structure').to_numpy(float); env_veg=(de.env=='vegetation').to_numpy(float)
day_cols=[(de.date==lev).to_numpy(float) for lev in day_levels]
qgt=np.array([math.radians(GT_LON-lon0)*math.cos(math.radians(lat0))*R, math.radians(GT_LAT-lat0)*R])


PEND=2*V; ENV1=PEND; ENV2=PEND+1; DAY0=PEND+2; PDIM=PEND+2+len(day_levels)
# raw arrays for final refinement
Praw=de[['x','y']].to_numpy(float); yraw=de.RSRP_use.to_numpy(float); wraw=de.w.to_numpy(float); viewraw=de.view.to_numpy(int)
envSraw=(de.env=='structure').to_numpy(float); envVraw=(de.env=='vegetation').to_numpy(float); dayraw=[(de.date==lev).to_numpy(float) for lev in day_levels]
# 10m spatial-cell proposal representation. Every raw row remains in final refinement; proposal uses robust cell summaries to remove pseudo-replication.
cell=de.groupby(['view','gx','gy','env','date'],as_index=False).agg(x=('x','median'),y=('y','median'),RSRP_use=('RSRP_use','median'),Accuracy=('Accuracy','median'),nraw=('RSRP_use','size'))
Pcell=cell[['x','y']].to_numpy(float); ycell=cell.RSRP_use.to_numpy(float); wcell=1/(1+(cell.Accuracy.to_numpy(float)/15.)**2); wcell/=wcell.mean(); viewcell=cell.view.to_numpy(int)
envScell=(cell.env=='structure').to_numpy(float); envVcell=(cell.env=='vegetation').to_numpy(float); daycell=[(cell.date==lev).to_numpy(float) for lev in day_levels]
qgt=np.array([math.radians(GT_LON-lon0)*math.cos(math.radians(lat0))*R, math.radians(GT_LAT-lat0)*R])

def arrays(rep):
    if rep=='cell': return Pcell,ycell,wcell,viewcell,envScell,envVcell,daycell
    return Praw,yraw,wraw,viewraw,envSraw,envVraw,dayraw

def design(q,rep='cell'):
    PP,YY,WW,VV,ES,EV,DC=arrays(rep); vec=PP-q[None,:]; dist=np.maximum(np.linalg.norm(vec,axis=1),1.0); z=-10*np.log10(dist/100.)
    cols=[]
    for j in range(V):
        m=(VV==j).astype(float); cols += [m,m*z]
    cols += [ES,EV]; cols += DC
    return np.column_stack(cols),dist,z

def ridge_matrix(p):
    M=np.zeros((p,p)); M[ENV1,ENV1]=LAM_ENV; M[ENV2,ENV2]=LAM_ENV
    for idx in range(DAY0,p): M[idx,idx]=LAM_DAY
    return M

def clipb(b):
    b=b.copy()
    for j in range(V): b[2*j]=np.clip(b[2*j],*PBOUNDS); b[2*j+1]=np.clip(b[2*j+1],*NBOUNDS)
    b[ENV1]=np.clip(b[ENV1],*EBOUNDS); b[ENV2]=np.clip(b[ENV2],*EBOUNDS)
    for idx in range(DAY0,len(b)): b[idx]=np.clip(b[idx],*DBOUNDS)
    return b

def iso(q,rep='cell'):
    PP,YY,WW,VV,ES,EV,DC=arrays(rep); X,dist,_=design(q,rep); vb=q[None,:]-PP; J=-(20/math.log(10))*vb/(dist[:,None]**2)
    sw=np.sqrt(WW); Xw=X*sw[:,None]; Jw=J*sw[:,None]; B=np.linalg.lstsq(Xw,Jw,rcond=1e-8)[0]; Jr=Jw-Xw@B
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
    a=np.abs(e); ii=np.argsort(a); a=a[ii]; ww=ww[ii]; cs=np.cumsum(ww); return float(a[np.searchsorted(cs,.5*cs[-1])])

def init_ls(q,rep='cell',yv=None):
    PP,YY,WW,VV,ES,EV,DC=arrays(rep); yv=YY if yv is None else yv; X,_,_=design(q,rep); sw=np.sqrt(WW); Xw=X*sw[:,None]; Rm=ridge_matrix(X.shape[1]);
    b=np.linalg.solve(Xw.T@Xw+Rm+1e-6*np.eye(X.shape[1]),Xw.T@(yv*sw)); return clipb(b)

def fit_smooth(q,loss,rep='cell',yv=None,it=16):
    PP,YY,WW,VV,ES,EV,DC=arrays(rep); yv=YY if yv is None else yv; X,_,_=design(q,rep); b=init_ls(q,rep,yv); Rm=ridge_matrix(X.shape[1])
    for _ in range(it):
        e=X@b-yv; wr=WW*weights(e,loss); sw=np.sqrt(wr); Xw=X*sw[:,None]; nb=np.linalg.solve(Xw.T@Xw+Rm+1e-6*np.eye(X.shape[1]),Xw.T@(yv*sw)); nb=clipb(nb)
        if np.linalg.norm(nb-b)<1e-5: b=nb; break
        b=nb
    e=X@b-yv; reg=LAM_ENV*(b[ENV1]**2+b[ENV2]**2)+LAM_DAY*np.sum(b[DAY0:]**2); obj=rho_mean(e,loss,WW)+reg
    bh=sum(int(b[2*j+1]<=1.001 or b[2*j+1]>=5.999) for j in range(V)); return obj,bh,b

def mr_score(b,q,rep='cell',yv=None):
    PP,YY,WW,VV,ES,EV,DC=arrays(rep); yv=YY if yv is None else yv; X,_,_=design(q,rep); e=X@b-yv; meds=[]
    for j in range(V):
        m=VV==j
        if m.sum()>=3: meds.append(wmedabs(e[m],WW[m]))
    reg=LAM_MR*sum((b[2*j]+80)**2+(b[2*j+1]-2)**2 for j in range(V))+LAM_ENV*(b[ENV1]**2+b[ENV2]**2)+LAM_DAY*np.sum(b[DAY0:]**2)
    return float(np.mean(meds)+reg)

def fit_mr(q,rep='cell',yv=None,cycles=3):
    PP,YY,WW,VV,ES,EV,DC=arrays(rep); yv=YY if yv is None else yv; b=init_ls(q,rep,yv); X,_,_=design(q,rep)
    for _ in range(cycles):
        shared=X[:,PEND:]@b[PEND:]
        for j in range(V):
            m=VV==j
            if m.sum()<3: continue
            Z=X[m,2*j:2*j+2]; target=yv[m]-shared[m]; ww=WW[m]
            def f(t): return wmedabs(Z@t-target,ww)+LAM_MR*((t[0]+80)**2+(t[1]-2)**2)
            best=None
            for st in [b[2*j:2*j+2],[-80,2]]:
                rr=minimize(f,st,method='Powell',bounds=[PBOUNDS,NBOUNDS],options={'maxiter':18,'maxfev':120,'xtol':4e-4,'ftol':2e-6}); cand=(f(rr.x),rr.x)
                if best is None or cand[0]<best[0]: best=cand
            b[2*j:2*j+2]=best[1]
        for idx,bnd in [(ENV1,EBOUNDS),(ENV2,EBOUNDS)]+[(i,DBOUNDS) for i in range(DAY0,PDIM)]:
            def fs(t): bb=b.copy(); bb[idx]=t; return mr_score(bb,q,rep,yv)
            rr=minimize_scalar(fs,bounds=bnd,method='bounded',options={'xatol':3e-3,'maxiter':20}); b[idx]=rr.x
    b=clipb(b); obj=mr_score(b,q,rep,yv); bh=sum(int(b[2*j+1]<=1.001 or b[2*j+1]>=5.999) for j in range(V)); return obj,bh,b

def fit(q,loss,rep='cell',yv=None,full=False): return fit_mr(q,rep,yv,5 if full else 2) if loss=='mrldf_l2' else fit_smooth(q,loss,rep,yv,24 if full else 12)
def common_evidence(q,b,rep='cell',yv=None):
    PP,YY,WW,VV,ES,EV,DC=arrays(rep); yv=YY if yv is None else yv; X,_,_=design(q,rep); e=X@b-yv; meds=[]
    for j in range(V):
        m=VV==j
        if m.sum()>=3: meds.append(wmedabs(e[m],WW[m]))
    return float(np.mean(meds))

def make_stage(centers,spacing,radius):
    S=set(); offs=np.arange(-radius,radius+.001,spacing)
    for c in centers:
        for dx in offs:
            for dy in offs:S.add((round(c[0]+dx,6),round(c[1]+dy,6)))
    return np.array(sorted(S),float)

def eval_grid(G,loss,rep='cell'):
    rec=[]
    for q in G:
        ok,rdom,minsep,mus,conc=sector_geom(q)
        if not ok: continue
        ii=iso(q,rep)
        if ii<GAMMA_ISO: continue
        o,bh,b=fit(q,loss,rep,None,False); M=common_evidence(q,b,rep,None); rec.append((bh,M,q.copy(),b,ii,rdom,minsep,o))
    return sorted(rec,key=lambda t:(t[0],t[1]))

def localize(loss):
    # proposal on spatial-cell representation, no GT
    PP=Pcell; xs=np.arange(math.floor((PP[:,0].min()-100)/100)*100,math.ceil((PP[:,0].max()+100)/100)*100+1,100); ys=np.arange(math.floor((PP[:,1].min()-100)/100)*100,math.ceil((PP[:,1].max()+100)/100)*100+1,100)
    r0=eval_grid(np.array([(x,y) for y in ys for x in xs],float),loss,'cell'); r1=eval_grid(make_stage([z[2] for z in r0[:3]],25,50),loss,'cell'); r2=eval_grid(make_stage([z[2] for z in r1[:3]],5,10),loss,'cell'); q=r2[0][2].copy()
    # raw-row spatially balanced final refinement around proposed basin; all valid rows retained
    center=q.copy(); lo=center-20; hi=center+20; cache={}
    def fo(t):
        qq=np.clip(t,lo,hi)
        ok,_,_,_,_=sector_geom(qq)
        if (not ok) or iso(qq,'raw')<GAMMA_ISO:return 1e6
        key=tuple(np.round(qq,2))
        if key not in cache:
            o,bh,bb=fit(qq,loss,'raw',None,False); M=common_evidence(qq,bb,'raw',None); cache[key]=(M,bh)
        M,bh=cache[key]; return M+1000*bh
    rr=minimize(fo,center,method='Nelder-Mead',options={'maxiter':26,'maxfev':42,'xatol':.5,'fatol':2e-5}); q=np.clip(rr.x,lo,hi)
    o,bh,b=fit(q,loss,'raw',None,True); M=common_evidence(q,b,'raw',None); ok,rdom,minsep,mus,conc=sector_geom(q); return {'loss':loss,'x_m':float(q[0]),'y_m':float(q[1]),'obj':float(M),'fit_obj':float(o),'boundary_hits':int(bh),'iso':float(iso(q,'raw')),'sector_Rdom':rdom,'sector_minsep_deg':minsep,'beta':b.tolist(),'proposal_x':float(center[0]),'proposal_y':float(center[1])}

def latlon(q): lat=lat0+math.degrees(q[1]/R); lon=lon0+math.degrees(q[0]/(R*math.cos(math.radians(lat0)))); return lat,lon

protocol={'site':'A','model':'target_eNB134620_sector_ID_geometry_gated_joint_view_specific_P100_n_no_environment_or_session_nuisance_common_B_MedAE_ranking','eligible_view_min_cells':8,'raw_rows':int(len(de)),'proposal_cells':int(len(cell)),'spatial_balancing':'all raw rows retained in final stage; per view-specific 10m cell repeated rows share spatial mass','proposal':'10m cell medians, 100m->25m->5m GT-free search; all estimators ranked by common lexicographic boundary-hits + balanced per-view MedAE','final':'raw-row spatially-balanced +-20m refinement','geometry':'sector-ID gate (dominant-sector circular concentration >=0.50, minimum sector-centroid separation >=60deg) AND projected joint-RSS isotropy >=0.03','sector_support_10m_cells':{str(k):int(v) for k,v in sector_support.items()},'MR_lambda':LAM_MR,'P100_bounds':PBOUNDS,'n_bounds':NBOUNDS,'GT_used_in_fit':False,'views':[list(map(float,k)) for k in keys]}
json.dump(protocol,open(OUT+'/FROZEN_PROTOCOL_V2.json','w'),ensure_ascii=False,indent=2)
cell.to_csv(OUT+'/results/proposal_cells.csv',index=False); sector_cells.to_csv(OUT+'/results/sector_geometry_cells.csv',index=False)
results=[]
for loss in LOSSES:
    t=time.time(); r=localize(loss); r['runtime_s']=time.time()-t; lat,lon=latlon(np.array([r['x_m'],r['y_m']])); r['lat']=lat;r['lon']=lon; results.append(r); print('DONE',loss,r['x_m'],r['y_m'],r['runtime_s'],flush=True)
pd.DataFrame([{k:v for k,v in r.items() if k!='beta'} for r in results]).to_csv(OUT+'/results/blind_v2.csv',index=False)
post=[]
for r in results:
    z={k:v for k,v in r.items() if k!='beta'}; z['gt_error_m']=float(np.linalg.norm(np.array([r['x_m'],r['y_m']])-qgt)); post.append(z)
pd.DataFrame(post).to_csv(OUT+'/results/posthoc_v2.csv',index=False)
pars=[]
for r in results:
    b=np.array(r['beta'])
    for j,k in enumerate(keys): pars.append({'loss':r['loss'],'view':j,'MNC':k[0],'ENodeBID':k[1],'PCI':k[2],'EARFCN':k[3],'LocalCellID':k[4],'P100':b[2*j],'n':b[2*j+1]})
pd.DataFrame(pars).to_csv(OUT+'/results/params_v2.csv',index=False)
print(pd.DataFrame(post)[['loss','gt_error_m','lat','lon','boundary_hits','iso']].to_string(index=False))
