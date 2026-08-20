import numpy as np,pandas as pd,math,time,os,json
from scipy.optimize import minimize,minimize_scalar
# Reuse target-eNB data construction/constants only.
src=open('/mnt/data/run_siteA_sector_geom_mrldf_core.py').read(); pre=src.split("# raw arrays for final refinement")[0]; ns={}; exec(pre,ns); globals().update(ns)
OUT='/mnt/data/SITE_A_PHYSICAL_PATTERN_20260819'; os.makedirs(OUT+'/results',exist_ok=True); os.makedirs(OUT+'/code',exist_ok=True)
# Restore true collection dates (base script disabled nuisance offsets for prior diagnostic).
ts=pd.to_datetime(de.Timestamp,utc=True,errors='coerce'); de['date']=ts.dt.strftime('%Y-%m-%d').fillna('unknown')
dates=sorted(de.date.unique().tolist()); ref_date=dates[0]; day_levels=dates[1:]
# Recompute spatial weights (all rows retained; repeat rows share 10m-cell mass).
gpsw=1/(1+(de.Accuracy.to_numpy(float)/15.)**2); cellcount=de.groupby(['view','gx','gy'])['view'].transform('size').to_numpy(float); de['w_raw']=gpsw/cellcount; de['w']=de.w_raw/de.w_raw.mean()
Praw=de[['x','y']].to_numpy(float); yraw=de.RSRP_use.to_numpy(float); wraw=de.w.to_numpy(float); viewraw=de.view.to_numpy(int); dayraw=[(de.date==lev).to_numpy(float) for lev in day_levels]
cell=de.groupby(['view','gx','gy','date'],as_index=False).agg(x=('x','median'),y=('y','median'),RSRP_use=('RSRP_use','median'),Accuracy=('Accuracy','median'),nraw=('RSRP_use','size'))
Pcell=cell[['x','y']].to_numpy(float); ycell=cell.RSRP_use.to_numpy(float); wcell=1/(1+(cell.Accuracy.to_numpy(float)/15.)**2); wcell/=wcell.mean(); viewcell=cell.view.to_numpy(int); daycell=[(cell.date==lev).to_numpy(float) for lev in day_levels]
# Fixed GT-free boresight from sector-ID-only basin and dominant-sector spatial support.
# It is independent of RSS and remains fixed for all estimators/stress trials.
def sec_score(q):
    mus={};conc={}
    for sid,g in sector_cells.groupby('sector_id'):
        th=np.arctan2(g.y.to_numpy(float)-q[1],g.x.to_numpy(float)-q[0]); z=np.mean(np.exp(1j*th)); mus[int(sid)]=float((np.degrees(np.angle(z))+360)%360); conc[int(sid)]=float(abs(z))
    if len(mus)<3:return 99.
    ang=sorted(mus.values()); gaps=np.diff(ang+[ang[0]+360]); return float(np.std(gaps)/120.+(1-conc[int(dominant_sector)]))
def mkstage(cs,sp,rad):
    S=set();o=np.arange(-rad,rad+.001,sp)
    for c in cs:
        for dx in o:
            for dy in o:S.add((round(c[0]+dx,6),round(c[1]+dy,6)))
    return np.array(sorted(S),float)
PP=sector_cells[['x','y']].to_numpy(float); xs=np.arange(math.floor((PP[:,0].min()-150)/100)*100,math.ceil((PP[:,0].max()+150)/100)*100+1,100); ys=np.arange(math.floor((PP[:,1].min()-150)/100)*100,math.ceil((PP[:,1].max()+150)/100)*100+1,100)
r0=sorted([(sec_score(q),q.copy()) for q in np.array([(x,y) for y in ys for x in xs],float)],key=lambda z:z[0]); r1=sorted([(sec_score(q),q.copy()) for q in mkstage([z[1] for z in r0[:3]],25,50)],key=lambda z:z[0]); r2=sorted([(sec_score(q),q.copy()) for q in mkstage([z[1] for z in r1[:3]],5,10)],key=lambda z:z[0]); qsec=r2[0][1]; rr=minimize(lambda t:sec_score(t),qsec,method='Nelder-Mead',options={'maxiter':100,'xatol':.1,'fatol':1e-7}); QSEC=rr.x
s1=sector_cells[sector_cells.sector_id==dominant_sector]; th=np.arctan2(s1.y.to_numpy(float)-QSEC[1],s1.x.to_numpy(float)-QSEC[0]); PHI=float(np.angle(np.mean(np.exp(1j*th))))
# 3GPP-like horizontal element pattern: HPBW=65 deg, Amax=30 dB. Effective scale kappa in [0,1].
HPBW=65.; AMAX=30.; KBOUND=(0.,1.); LAM_DAY=.01
PEND=2*V; KIDX=PEND; DAY0=PEND+1; PDIM=DAY0+len(day_levels)
def arrays(rep):
    if rep=='cell': return Pcell,ycell,wcell,viewcell,daycell
    return Praw,yraw,wraw,viewraw,dayraw
def pat(q,PP):
    ang=np.arctan2(PP[:,1]-q[1],PP[:,0]-q[0]); dd=(ang-PHI+np.pi)%(2*np.pi)-np.pi; deg=np.degrees(dd); return -np.minimum(12*(deg/HPBW)**2,AMAX)
def design(q,rep='cell'):
    PP,YY,WW,VV,DC=arrays(rep); dist=np.maximum(np.linalg.norm(PP-q[None,:],axis=1),1.0); z=-10*np.log10(dist/100.)
    cols=[]
    for j in range(V):
        m=(VV==j).astype(float); cols += [m,m*z]
    cols += [pat(q,PP)]; cols += DC
    return np.column_stack(cols),dist,z
def clipb(b):
    b=b.copy()
    for j in range(V): b[2*j]=np.clip(b[2*j],*PBOUNDS); b[2*j+1]=np.clip(b[2*j+1],*NBOUNDS)
    b[KIDX]=np.clip(b[KIDX],*KBOUND)
    for i in range(DAY0,len(b)): b[i]=np.clip(b[i],*DBOUNDS)
    return b
def ridge(p):
    M=np.zeros((p,p));
    for i in range(DAY0,p):M[i,i]=LAM_DAY
    return M
def iso(q,rep='cell'):
    PP,YY,WW,VV,DC=arrays(rep); X,dist,_=design(q,rep); vb=q[None,:]-PP; J=-(20/math.log(10))*vb/(dist[:,None]**2); sw=np.sqrt(WW); Xw=X*sw[:,None]; Jw=J*sw[:,None]; B=np.linalg.lstsq(Xw,Jw,rcond=1e-8)[0]; Jr=Jw-Xw@B; ev=np.linalg.eigvalsh((Jr.T@Jr)/len(Jr)); return float(ev[0]/max(ev.sum(),1e-15))
def weights(e,loss):
    a=np.abs(e); eps=1e-9
    if loss=='l2':return np.ones_like(e)
    if loss=='huber':return np.where(a<=HDELTA,1,HDELTA/np.maximum(a,eps))
    if loss=='softl1':return 1/np.sqrt(1+(e/SF)**2)
    if loss=='cauchy':return 1/(1+(e/CF)**2)
    if loss=='smr':
        z=ALPHA*e;o=np.ones_like(e);m=np.abs(z)>1e-7;o[m]=np.tanh(z[m])/z[m];return np.maximum(o,1e-5)
    raise ValueError
def rho(e,loss,ww):
    a=np.abs(e)
    if loss=='l2':r=.5*e*e
    elif loss=='huber':r=np.where(a<=HDELTA,.5*e*e,HDELTA*(a-.5*HDELTA))
    elif loss=='softl1':r=SF**2*(np.sqrt(1+(e/SF)**2)-1)
    elif loss=='cauchy':r=.5*CF**2*np.log1p((e/CF)**2)
    elif loss=='smr':z=ALPHA*e;r=(np.logaddexp(z,-z)-math.log(2))/(ALPHA**2)
    return float(np.sum(ww*r)/np.sum(ww))
def wmed(e,ww):
    a=np.abs(e);ii=np.argsort(a);a=a[ii];ww=ww[ii];cs=np.cumsum(ww);return float(a[np.searchsorted(cs,.5*cs[-1])])
def init_ls(q,rep,yv):
    PP,YY,WW,VV,DC=arrays(rep);X,_,_=design(q,rep);sw=np.sqrt(WW);Xw=X*sw[:,None];b=np.linalg.solve(Xw.T@Xw+ridge(X.shape[1])+1e-6*np.eye(X.shape[1]),Xw.T@(yv*sw));return clipb(b)
def smooth(q,loss,rep,yv,it=18):
    PP,YY,WW,VV,DC=arrays(rep);X,_,_=design(q,rep);b=init_ls(q,rep,yv);Rm=ridge(X.shape[1])
    for _ in range(it):
        e=X@b-yv;wr=WW*weights(e,loss);sw=np.sqrt(wr);Xw=X*sw[:,None];nb=np.linalg.solve(Xw.T@Xw+Rm+1e-6*np.eye(X.shape[1]),Xw.T@(yv*sw));nb=clipb(nb)
        if np.linalg.norm(nb-b)<1e-5:b=nb;break
        b=nb
    e=X@b-yv;obj=rho(e,loss,WW)+LAM_DAY*np.sum(b[DAY0:]**2);bh=sum(int(b[2*j+1]<=1.001 or b[2*j+1]>=5.999) for j in range(V));return obj,bh,b
def mrscore(b,q,rep,yv):
    PP,YY,WW,VV,DC=arrays(rep);X,_,_=design(q,rep);e=X@b-yv;med=[]
    for j in range(V):
        m=VV==j
        if m.sum()>=3:med.append(wmed(e[m],WW[m]))
    reg=LAM_MR*sum((b[2*j]+80)**2+(b[2*j+1]-2)**2 for j in range(V))+LAM_DAY*np.sum(b[DAY0:]**2)
    return float(np.mean(med)+reg)
def mrfit(q,rep,yv,cycles=3):
    PP,YY,WW,VV,DC=arrays(rep);X,_,_=design(q,rep);b=init_ls(q,rep,yv)
    for _ in range(cycles):
        shared=X[:,KIDX:]@b[KIDX:]
        for j in range(V):
            m=VV==j;Z=X[m,2*j:2*j+2];tar=yv[m]-shared[m];ww=WW[m]
            def f(t):return wmed(Z@t-tar,ww)+LAM_MR*((t[0]+80)**2+(t[1]-2)**2)
            best=None
            for st in [b[2*j:2*j+2],[-80,2]]:
                rr=minimize(f,st,method='Powell',bounds=[PBOUNDS,NBOUNDS],options={'maxiter':20,'maxfev':140,'xtol':3e-4,'ftol':2e-6});cand=(f(rr.x),rr.x)
                if best is None or cand[0]<best[0]:best=cand
            b[2*j:2*j+2]=best[1]
        # shared kappa + day offsets by 1D coordinate descent
        for idx,bnd in [(KIDX,KBOUND)]+[(i,DBOUNDS) for i in range(DAY0,PDIM)]:
            def ff(t):bb=b.copy();bb[idx]=t;return mrscore(bb,q,rep,yv)
            rr=minimize_scalar(ff,bounds=bnd,method='bounded',options={'xatol':2e-3,'maxiter':24});b[idx]=rr.x
    b=clipb(b);obj=mrscore(b,q,rep,yv);bh=sum(int(b[2*j+1]<=1.001 or b[2*j+1]>=5.999) for j in range(V));return obj,bh,b
def fit(q,loss,rep,yv,full=False):return mrfit(q,rep,yv,5 if full else 2) if loss=='mrldf_l2' else smooth(q,loss,rep,yv,26 if full else 12)
def evidence(q,b,rep,yv):
    PP,YY,WW,VV,DC=arrays(rep);X,_,_=design(q,rep);e=X@b-yv;med=[]
    for j in range(V):
        m=VV==j
        if m.sum()>=3:med.append(wmed(e[m],WW[m]))
    return float(np.mean(med))
def sector_ok(q):return sector_geom(q)[0]
def stage(cs,sp,rad):return mkstage(cs,sp,rad)
def evalG(G,loss,rep,yv):
    rec=[]
    for q in G:
        if not sector_ok(q) or iso(q,rep)<GAMMA_ISO:continue
        o,bh,b=fit(q,loss,rep,yv,False);M=evidence(q,b,rep,yv);rec.append((bh,M,q.copy(),b,o))
    return sorted(rec,key=lambda z:(z[0],z[1]))
def localize(loss,yrc=None,ycc=None):
    yrc=yraw if yrc is None else yrc;ycc=ycell if ycc is None else ycc;PP=Pcell;xs=np.arange(math.floor((PP[:,0].min()-100)/100)*100,math.ceil((PP[:,0].max()+100)/100)*100+1,100);ys=np.arange(math.floor((PP[:,1].min()-100)/100)*100,math.ceil((PP[:,1].max()+100)/100)*100+1,100)
    r0=evalG(np.array([(x,y) for y in ys for x in xs],float),loss,'cell',ycc);r1=evalG(stage([z[2] for z in r0[:3]],25,50),loss,'cell',ycc);r2=evalG(stage([z[2] for z in r1[:3]],5,10),loss,'cell',ycc);q=r2[0][2].copy();center=q.copy();lo=center-20;hi=center+20
    def fo(t):
        qq=np.clip(t,lo,hi)
        if not sector_ok(qq) or iso(qq,'raw')<GAMMA_ISO:return 1e6
        o,bh,b=fit(qq,loss,'raw',yrc,False);return evidence(qq,b,'raw',yrc)+1000*bh
    rr=minimize(fo,center,method='Nelder-Mead',options={'maxiter':30,'maxfev':50,'xatol':.4,'fatol':2e-5});q=np.clip(rr.x,lo,hi);o,bh,b=fit(q,loss,'raw',yrc,True);return q,o,bh,b,evidence(q,b,'raw',yrc)
def latlon(q):return lat0+math.degrees(q[1]/R),lon0+math.degrees(q[0]/(R*math.cos(math.radians(lat0))))
protocol={'site':'A','target_eNB':134620,'model':'shared_xy + view-specific_P100_n + common_effective_3GPP_horizontal_pattern + date_offsets','pattern':'A_H=-min(12*(dphi/65deg)^2,30dB), scaled by kappa in [0,1]','boresight_source':'sector-ID-only QSEC + dominant-sector circular bearing mean; no RSRP, no GT','boresight_deg':float((np.degrees(PHI)+360)%360),'QSEC':[float(x) for x in QSEC],'all_valid_target_RSRP_retained':True,'search':'100->25->5m + bounded NM; same all estimators','losses':LOSSES,'GT_used_in_fit':False}
json.dump(protocol,open(OUT+'/FROZEN_PROTOCOL.json','w'),indent=2)
rows=[];pars=[]
for loss in LOSSES:
    t=time.time();q,o,bh,b,M=localize(loss);lat,lon=latlon(q);err=float(np.linalg.norm(q-qgt));rows.append({'loss':loss,'x_m':q[0],'y_m':q[1],'gt_error_m':err,'MedAE':M,'fit_obj':o,'boundary_hits':bh,'kappa_pattern':b[KIDX],'lat':lat,'lon':lon,'runtime_s':time.time()-t});
    for j,k in enumerate(keys):pars.append({'loss':loss,'view':j,'PCI':k[2],'EARFCN':k[3],'LocalCellID':k[4],'P100':b[2*j],'n':b[2*j+1]})
    print('DONE',loss,round(err,3),'kappa',round(float(b[KIDX]),3),flush=True)
pd.DataFrame(rows).to_csv(OUT+'/results/clean_posthoc.csv',index=False);pd.DataFrame(pars).to_csv(OUT+'/results/params.csv',index=False);cell.to_csv(OUT+'/results/proposal_cells.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False))
