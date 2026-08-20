import numpy as np,pandas as pd,math,os,json,argparse
from scipy.optimize import minimize,minimize_scalar
# load data + base helpers only
src=open('/mnt/data/run_siteA_sector_geom_mrldf_core.py').read(); pre=src.split('results=[]')[0]; ns={}; exec(pre,ns); globals().update(ns)

parser=argparse.ArgumentParser()
parser.add_argument('--mode',choices=['boundary','carrier'],required=True)
parser.add_argument('--subset',default='all')
parser.add_argument('--condition',default='all')
args=parser.parse_args()

# sector-ID basin, independent of RSS and GT

def sector_score(q):
    mus={};conc={}
    for sid,g in sector_cells.groupby('sector_id'):
        th=np.arctan2(g.y.to_numpy(float)-q[1],g.x.to_numpy(float)-q[0]); z=np.mean(np.exp(1j*th)); mus[int(sid)]=float((np.degrees(np.angle(z))+360)%360);conc[int(sid)]=float(abs(z))
    if len(mus)<3:return 99.0
    ang=sorted(mus.values()); gaps=np.diff(ang+[ang[0]+360]); return float(np.std(gaps)/120.0+(1.0-conc[int(dominant_sector)]))
PP0=sector_cells[['x','y']].to_numpy(float)
xs=np.arange(math.floor((PP0[:,0].min()-150)/100)*100,math.ceil((PP0[:,0].max()+150)/100)*100+1,100)
ys=np.arange(math.floor((PP0[:,1].min()-150)/100)*100,math.ceil((PP0[:,1].max()+150)/100)*100+1,100)
r0=sorted([(sector_score(q),q.copy()) for q in np.array([(x,y) for y in ys for x in xs],float)],key=lambda z:z[0])
r1=sorted([(sector_score(q),q.copy()) for q in make_stage([z[1] for z in r0[:3]],25,50)],key=lambda z:z[0])
r2=sorted([(sector_score(q),q.copy()) for q in make_stage([z[1] for z in r1[:3]],5,10)],key=lambda z:z[0]); q0=r2[0][1]
rr=minimize(lambda t:sector_score(t),q0,method='Nelder-Mead',options={'maxiter':100,'xatol':.1,'fatol':1e-7}); QSEC=rr.x; TRUST=37.5
G=np.array([(QSEC[0]+dx,QSEC[1]+dy) for dx in np.arange(-TRUST,TRUST+1e-9,5.) for dy in np.arange(-TRUST,TRUST+1e-9,5.)],float)

orig_de=de.copy(); orig_keys=list(keys)

def configure(sel, nmin):
    global de,keys,V,PEND,ENV1,ENV2,DAY0,PDIM,Praw,yraw,wraw,viewraw,envSraw,envVraw,dayraw,cell,Pcell,ycell,wcell,viewcell,envScell,envVcell,daycell,NBOUNDS
    sel=list(sel); ks=[orig_keys[i] for i in sel]
    sub=orig_de[orig_de['view'].isin(sel)].copy()
    mp={old:new for new,old in enumerate(sel)}; sub['view']=sub['view'].map(mp).astype(int)
    de=sub.reset_index(drop=True); keys=ks; V=len(keys); NBOUNDS=(float(nmin),6.)
    PEND=2*V; ENV1=PEND; ENV2=PEND+1; DAY0=PEND+2; PDIM=PEND+2
    Praw=de[['x','y']].to_numpy(float); yraw=de.RSRP_use.to_numpy(float); wraw=de.w.to_numpy(float); viewraw=de.view.to_numpy(int)
    envSraw=np.zeros(len(de)); envVraw=np.zeros(len(de)); dayraw=[]
    cell=de.groupby(['view','gx','gy'],as_index=False).agg(x=('x','median'),y=('y','median'),RSRP_use=('RSRP_use','median'),Accuracy=('Accuracy','median'),nraw=('RSRP_use','size'))
    Pcell=cell[['x','y']].to_numpy(float); ycell=cell.RSRP_use.to_numpy(float); wcell=1/(1+(cell.Accuracy.to_numpy(float)/15.)**2); wcell/=wcell.mean(); viewcell=cell.view.to_numpy(int)
    envScell=np.zeros(len(cell)); envVcell=np.zeros(len(cell)); daycell=[]


def arrays2(rep):
    if rep=='cell': return Pcell,ycell,wcell,viewcell
    return Praw,yraw,wraw,viewraw

def design2(q,rep='cell'):
    PP,YY,WW,VV=arrays2(rep); dist=np.maximum(np.linalg.norm(PP-q[None,:],axis=1),1.); z=-10*np.log10(dist/100.)
    cols=[]
    for j in range(V):
        m=(VV==j).astype(float); cols += [m,m*z]
    return np.column_stack(cols),dist

def clip2(b):
    b=b.copy()
    for j in range(V): b[2*j]=np.clip(b[2*j],*PBOUNDS); b[2*j+1]=np.clip(b[2*j+1],*NBOUNDS)
    return b

def iso2(q,rep='cell'):
    PP,YY,WW,VV=arrays2(rep); X,dist=design2(q,rep); vb=q[None,:]-PP; J=-(20/math.log(10))*vb/(dist[:,None]**2)
    sw=np.sqrt(WW); Xw=X*sw[:,None]; Jw=J*sw[:,None]
    B=np.linalg.lstsq(Xw,Jw,rcond=1e-8)[0]; Jr=Jw-Xw@B; ev=np.linalg.eigvalsh((Jr.T@Jr)/len(Jr)); return float(ev[0]/max(ev.sum(),1e-15))

def wmed(e,ww):
    a=np.abs(e); ii=np.argsort(a); a=a[ii]; ww=ww[ii]; cs=np.cumsum(ww); return float(a[np.searchsorted(cs,.5*cs[-1])])

def init_matched(q,rep='cell'):
    PP,YY,WW,VV=arrays2(rep); X,_=design2(q,rep); sw=np.sqrt(WW); Xw=X*sw[:,None]
    M=np.eye(2*V)*LAM_MR; b0=np.tile(np.array([-80.,2.]),V)
    rhs=Xw.T@(YY*sw)+M@b0; return clip2(np.linalg.solve(Xw.T@Xw+M+1e-6*np.eye(2*V),rhs))

def smooth_fit(q,loss,rep='cell',it=18):
    PP,YY,WW,VV=arrays2(rep); X,_=design2(q,rep); b=init_matched(q,rep); M=np.eye(2*V)*LAM_MR; b0=np.tile(np.array([-80.,2.]),V)
    for _ in range(it):
        e=X@b-YY; wr=WW*weights(e,loss); sw=np.sqrt(wr); Xw=X*sw[:,None]
        rhs=Xw.T@(YY*sw)+M@b0; nb=clip2(np.linalg.solve(Xw.T@Xw+M+1e-6*np.eye(2*V),rhs))
        if np.linalg.norm(nb-b)<1e-5: b=nb; break
        b=nb
    e=X@b-YY; reg=LAM_MR*np.sum((b-b0)**2); obj=rho_mean(e,loss,WW)+reg
    bh=sum(int(b[2*j+1]<=NBOUNDS[0]+1e-3 or b[2*j+1]>=NBOUNDS[1]-1e-3) for j in range(V))
    return float(obj),int(bh),b

def mr_obj(b,q,rep='cell'):
    PP,YY,WW,VV=arrays2(rep); X,_=design2(q,rep); e=X@b-YY; meds=[]
    for j in range(V):
        m=VV==j
        if m.sum()>=3: meds.append(wmed(e[m],WW[m]))
    b0=np.tile(np.array([-80.,2.]),V); return float(np.mean(meds)+LAM_MR*np.sum((b-b0)**2))

def mr_fit(q,rep='cell',cycles=3):
    PP,YY,WW,VV=arrays2(rep); X,_=design2(q,rep); b=init_matched(q,rep)
    for _ in range(cycles):
        for j in range(V):
            m=VV==j; Z=X[m,2*j:2*j+2]; target=YY[m]; ww=WW[m]
            def f(t): return wmed(Z@t-target,ww)+LAM_MR*((t[0]+80)**2+(t[1]-2)**2)
            best=None
            for st in [b[2*j:2*j+2],[-80,2]]:
                rr=minimize(f,st,method='Powell',bounds=[PBOUNDS,NBOUNDS],options={'maxiter':20,'maxfev':140,'xtol':4e-4,'ftol':2e-6}); cand=(f(rr.x),rr.x)
                if best is None or cand[0]<best[0]: best=cand
            b[2*j:2*j+2]=best[1]
    b=clip2(b); obj=mr_obj(b,q,rep); bh=sum(int(b[2*j+1]<=NBOUNDS[0]+1e-3 or b[2*j+1]>=NBOUNDS[1]-1e-3) for j in range(V)); return obj,bh,b

def fit2(q,loss,rep='cell',full=False): return mr_fit(q,rep,5 if full else 2) if loss=='mrldf_l2' else smooth_fit(q,loss,rep,24 if full else 12)

def localize(loss,boundary_rank=True):
    rec=[]
    for q in G:
        if iso2(q,'cell')<GAMMA_ISO: continue
        o,bh,b=fit2(q,loss,'cell',False); rec.append((bh,o,q.copy(),b))
    if not rec: return None
    rec.sort(key=(lambda z:(z[0],z[1])) if boundary_rank else (lambda z:z[1]))
    q=rec[0][2].copy(); lo=QSEC-TRUST; hi=QSEC+TRUST
    def fo(t):
        qq=np.clip(t,lo,hi)
        if iso2(qq,'raw')<GAMMA_ISO:return 1e6
        o,bh,b=fit2(qq,loss,'raw',False)
        return o+(1000*bh if boundary_rank else 0.)
    rr=minimize(fo,q,method='Nelder-Mead',options={'maxiter':45,'maxfev':75,'xatol':.25,'fatol':1e-5}); q=np.clip(rr.x,lo,hi); o,bh,b=fit2(q,loss,'raw',True)
    return {'loss':loss,'x_m':q[0],'y_m':q[1],'gt_error_m':float(np.linalg.norm(q-qgt)),'fit_obj':o,'boundary_hits':bh,'iso':iso2(q,'raw'),'n_values':'|'.join(f'{b[2*j+1]:.6f}' for j in range(V)),'P100_values':'|'.join(f'{b[2*j]:.6f}' for j in range(V))}

OUT='/mnt/data/SITE_A_BOUNDARY_CARRIER_ABLATION_20260819';os.makedirs(OUT,exist_ok=True)
rows=[]
if args.mode=='boundary':
    conditions=[('B_on_n1',1.0,True),('B_off_n1',1.0,False),('B_on_n05',0.5,True),('B_off_n05',0.5,False)]
    for cname,nmin,br in conditions:
        if args.condition!='all' and cname!=args.condition: continue
        configure([0,1,2],nmin)
        for loss in LOSSES:
            r=localize(loss,br); r.update(condition=cname,nmin=nmin,boundary_rank=br,subset='1+2+3'); rows.append(r); print(cname,loss,round(r['gt_error_m'],3),r['boundary_hits'],r['n_values'],flush=True)
elif args.mode=='carrier':
    subset_map={'12':[0,1],'13':[0,2],'23':[1,2],'123':[0,1,2]}
    sels=[args.subset] if args.subset!='all' else ['12','13','23','123']
    for s in sels:
        configure(subset_map[s],1.0)
        for loss in LOSSES:
            r=localize(loss,True); r.update(condition='carrier_ablation',nmin=1.0,boundary_rank=True,subset=s); rows.append(r); print(s,loss,round(r['gt_error_m'],3),r['boundary_hits'],r['n_values'],flush=True)

fn='boundary_diagnostic.csv' if args.mode=='boundary' else f'carrier_ablation_{args.subset}.csv'
pd.DataFrame(rows).to_csv(os.path.join(OUT,fn),index=False)
json.dump({'QSEC':QSEC.tolist(),'sector_only_posthoc_error_m':float(np.linalg.norm(QSEC-qgt)),'matched_regularization':{'lambda':LAM_MR,'prior':[-80,2]},'notes':'Diagnostic only; GT used only after localization for error. Sector-ID basin unchanged across all conditions.'},open(os.path.join(OUT,'protocol.json'),'w'),indent=2)
