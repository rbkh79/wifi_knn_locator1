import numpy as np,pandas as pd,math,time,os,json
from scipy.optimize import minimize
src=open('/mnt/data/run_siteA_sector_geom_mrldf_core.py').read();pre=src.split('results=[]')[0];ns={};exec(pre,ns);globals().update(ns)
OUT3='/mnt/data/SITE_A_SIG_BASIN_MRLDF_20260819';os.makedirs(OUT3+'/results',exist_ok=True);os.makedirs(OUT3+'/code',exist_ok=True)
# Pure sector-ID geometry score: no RSRP and no GT.
def sector_score(q):
    mus={};conc={}
    for sid,g in sector_cells.groupby('sector_id'):
        th=np.arctan2(g.y.to_numpy(float)-q[1],g.x.to_numpy(float)-q[0]);z=np.mean(np.exp(1j*th));mus[int(sid)]=float((np.degrees(np.angle(z))+360)%360);conc[int(sid)]=float(abs(z))
    if len(mus)<3:return 99.0
    ang=sorted(mus.values());gaps=np.diff(ang+[ang[0]+360]);return float(np.std(gaps)/120.0+(1.0-conc[int(dominant_sector)]))
def sig_basin():
    PP=sector_cells[['x','y']].to_numpy(float);xs=np.arange(math.floor((PP[:,0].min()-150)/100)*100,math.ceil((PP[:,0].max()+150)/100)*100+1,100);ys=np.arange(math.floor((PP[:,1].min()-150)/100)*100,math.ceil((PP[:,1].max()+150)/100)*100+1,100)
    r0=sorted([(sector_score(q),q.copy()) for q in np.array([(x,y) for y in ys for x in xs],float)],key=lambda z:z[0])
    r1=sorted([(sector_score(q),q.copy()) for q in make_stage([z[1] for z in r0[:3]],25,50)],key=lambda z:z[0])
    r2=sorted([(sector_score(q),q.copy()) for q in make_stage([z[1] for z in r1[:3]],5,10)],key=lambda z:z[0]);q0=r2[0][1]
    rr=minimize(lambda t:sector_score(t),q0,method='Nelder-Mead',options={'maxiter':100,'xatol':.1,'fatol':1e-7});return rr.x,float(sector_score(rr.x))
QSEC,SSEC=sig_basin(); TRUST=37.5
# Search grid in fixed sector basin, common MedAE ranking; no boundary-hit ranking advantage.
def basin_grid(sp=5.0):
    offs=np.arange(-TRUST,TRUST+1e-9,sp);return np.array([(QSEC[0]+dx,QSEC[1]+dy) for dx in offs for dy in offs],float)
G=basin_grid(5.0)
def localize_sig(loss,yrc=None,ycc=None):
    yrc=yraw if yrc is None else yrc; ycc=ycell if ycc is None else ycc
    rec=[]
    for q in G:
        if iso(q,'cell')<GAMMA_ISO:continue
        o,bh,b=fit(q,loss,'cell',ycc,False);M=common_evidence(q,b,'cell',ycc);rec.append((M,q.copy(),bh,b,o))
    rec.sort(key=lambda z:z[0]);q=rec[0][1].copy();lo=QSEC-TRUST;hi=QSEC+TRUST;cache={}
    def fo(t):
        qq=np.clip(t,lo,hi)
        if iso(qq,'raw')<GAMMA_ISO:return 1e6
        key=tuple(np.round(qq,2))
        if key not in cache:
            o,bh,b=fit(qq,loss,'raw',yrc,False);cache[key]=(common_evidence(qq,b,'raw',yrc),bh)
        return cache[key][0]
    rr=minimize(fo,q,method='Nelder-Mead',options={'maxiter':40,'maxfev':65,'xatol':.25,'fatol':1e-5});q=np.clip(rr.x,lo,hi);o,bh,b=fit(q,loss,'raw',yrc,True);M=common_evidence(q,b,'raw',yrc)
    return {'loss':loss,'x_m':float(q[0]),'y_m':float(q[1]),'MedAE_evidence':float(M),'fit_obj':float(o),'boundary_hits':int(bh),'iso':float(iso(q,'raw')),'beta':b.tolist()}
def latlon(q):
    lat=lat0+math.degrees(q[1]/R);lon=lon0+math.degrees(q[0]/(R*math.cos(math.radians(lat0))));return lat,lon
protocol={'site':'A','target_eNB':134620,'architecture':'Sector-ID Geometry Basin + Joint Multi-View P100,n + MR-LDF/comparator fit','sector_basin_uses_RSRP':False,'sector_basin_uses_GT':False,'sector_geometry_score':'std(three circular sector-centroid gaps)/120 + (1-dominant-sector concentration)','trust_radius_m':TRUST,'ranking_inside_basin':'common balanced per-view MedAE only; boundary hits recorded but not ranked','propagation_views':[list(map(float,k)) for k in keys],'all_target_eNB_RSRP_outliers_removed':False,'MR_lambda':LAM_MR,'spatial_balance':'10m cell mass + GPS Accuracy weight','GT_used_in_execution':False}
json.dump(protocol,open(OUT3+'/FROZEN_PROTOCOL.json','w'),indent=2);sector_cells.to_csv(OUT3+'/results/sector_geometry_cells.csv',index=False);cell.to_csv(OUT3+'/results/proposal_cells.csv',index=False)
results=[]
for loss in LOSSES:
    t=time.time();r=localize_sig(loss);r['runtime_s']=time.time()-t;lat,lon=latlon(np.array([r['x_m'],r['y_m']]));r['lat']=lat;r['lon']=lon;r['gt_error_m']=float(np.linalg.norm(np.array([r['x_m'],r['y_m']])-qgt));results.append(r);print('DONE',loss,round(r['gt_error_m'],3),flush=True)
pd.DataFrame([{k:v for k,v in r.items() if k!='beta'} for r in results]).to_csv(OUT3+'/results/clean_posthoc.csv',index=False)
pars=[]
for r in results:
 b=np.array(r['beta'])
 for j,k in enumerate(keys):pars.append({'loss':r['loss'],'view':j,'MNC':k[0],'ENodeBID':k[1],'PCI':k[2],'EARFCN':k[3],'LocalCellID':k[4],'P100':b[2*j],'n':b[2*j+1]})
pd.DataFrame(pars).to_csv(OUT3+'/results/params.csv',index=False)
meta={'sector_basin_x_m':float(QSEC[0]),'sector_basin_y_m':float(QSEC[1]),'sector_score':float(SSEC),'posthoc_sector_basin_gt_error_m':float(np.linalg.norm(QSEC-qgt)),'sector_support_10m_cells':{str(k):int(v) for k,v in sector_support.items()}}
json.dump(meta,open(OUT3+'/results/sector_basin_meta.json','w'),indent=2)
print('QSEC',QSEC,'posthoc err',np.linalg.norm(QSEC-qgt));print(pd.DataFrame([{k:v for k,v in r.items() if k!='beta'} for r in results])[['loss','gt_error_m','MedAE_evidence','boundary_hits','lat','lon']].to_string(index=False))
