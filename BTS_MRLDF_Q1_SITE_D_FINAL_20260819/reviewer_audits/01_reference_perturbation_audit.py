#!/usr/bin/env python3
from pathlib import Path
import math, zipfile, io, tempfile
import numpy as np, pandas as pd

ROOT=Path(__file__).resolve().parents[1]
OUT=Path(__file__).resolve().parent
R=6371000.0
RADII=[0.,5.,10.,15.,20.]
ANGLES=np.arange(0,360,5,dtype=float)
MR='mrldf_l2'


def shift_grid():
    rows=[(0.,0.,0.,0.)]
    for r in RADII[1:]:
        for a in ANGLES:
            t=np.deg2rad(a); rows.append((r,a,r*np.cos(t),r*np.sin(t)))
    return pd.DataFrame(rows,columns=['radius_m','angle_deg','dx_m','dy_m'])


def read_maybe(path):
    df=pd.read_excel(path)
    if len(df.columns)==1 and ',' in str(df.columns[0]):
        txt=str(df.columns[0])+'\n'+'\n'.join(df.iloc[:,0].astype(str).tolist())
        return pd.read_csv(io.StringIO(txt))
    return df


def site_a_qgt():
    frames=[]
    for zname,prefix in [('siteA_base_dataset_20260818.zip','base_'),('siteA_new_campaign_20260819.zip','out2_')]:
        zp=ROOT/'site_a_final_real_outlier'/'source_inputs'/zname
        with zipfile.ZipFile(zp) as z:
            for n in z.namelist():
                if not n.lower().endswith('.xlsx') or 'fingerprints' in n.lower(): continue
                with z.open(n) as f:
                    data=f.read()
                with tempfile.NamedTemporaryFile(suffix='.xlsx') as tf:
                    tf.write(data); tf.flush(); q=read_maybe(tf.name)
                q['source_file']=prefix+Path(n).name; frames.append(q)
    raw=pd.concat(frames,ignore_index=True,sort=False)
    for c in ['Latitude','Longitude','Accuracy','MNC','ENodeBID','RSRP','SignalStrength']:
        raw[c]=pd.to_numeric(raw.get(c),errors='coerce')
    raw['RSRP_use']=raw['RSRP'].where(raw['RSRP'].notna(),raw['SignalStrength'])
    d=raw[(raw.Accuracy<=30)&raw.RSRP_use.between(-150,-20)&raw.Latitude.notna()&raw.Longitude.notna()].copy()
    d=d[(d.MNC==35)&(d.ENodeBID==134620)]
    lat0=float(d.Latitude.median()); lon0=float(d.Longitude.median())
    gtlat,gtlon=36.3087248,59.5282378
    return np.array([math.radians(gtlon-lon0)*math.cos(math.radians(lat0))*R, math.radians(gtlat-lat0)*R])


def site_c_qgt():
    raw=pd.read_csv(ROOT/'site_c_joint_real_env'/'data'/'dataset_c1_combined_raw.csv')
    for c in ['Accuracy','RSRP','Latitude','Longitude','MNC','ENodeBID']:
        raw[c]=pd.to_numeric(raw[c],errors='coerce')
    d=raw[(raw.Accuracy<=30)&raw.RSRP.between(-150,-20)&raw.Latitude.notna()&raw.Longitude.notna()].copy()
    d=d[((d.MNC==35)&(d.ENodeBID==134472))|((d.MNC==11)&(d.ENodeBID==521400))]
    lat0=float(d.Latitude.median()); lon0=float(d.Longitude.median())
    gtlat,gtlon=36.334399,59.635766
    return np.array([math.radians(gtlon-lon0)*math.cos(math.radians(lat0))*R, math.radians(gtlat-lat0)*R])


def summarize_site(site, df, method_col, qgt):
    g=shift_grid(); detail=[]
    methods=sorted(df[method_col].unique())
    for _,s in g.iterrows():
        gt=qgt+np.array([s.dx_m,s.dy_m])
        tmp=[]
        for m in methods:
            z=df[df[method_col]==m]
            e=np.hypot(z.x_m.to_numpy()-gt[0],z.y_m.to_numpy()-gt[1])
            tmp.append(dict(site=site,radius_m=s.radius_m,angle_deg=s.angle_deg,dx_m=s.dx_m,dy_m=s.dy_m,method=m,
                            runs=len(e),mean_error_m=float(np.mean(e)),median_error_m=float(np.median(e)),p90_error_m=float(np.quantile(e,.9)),retain50=float(np.mean(e<=50))))
        best=min(x['mean_error_m'] for x in tmp)
        for x in tmp: x['best_mean']=int(abs(x['mean_error_m']-best)<1e-10)
        detail.extend(tmp)
    det=pd.DataFrame(detail)
    det.to_csv(OUT/f'gt_reference_perturbation_{site.lower()}_detail.csv',index=False)
    # pairwise against strongest conventional method at each shift and named baselines
    rows=[]
    mr=det[det.method==MR].set_index(['radius_m','angle_deg'])
    base_methods=[m for m in methods if m!=MR]
    for b in base_methods:
        bb=det[det.method==b].set_index(['radius_m','angle_deg'])
        d=bb.mean_error_m-mr.mean_error_m
        rows.append(dict(site=site,baseline=b,n_shifts=len(d),min_margin_m=float(d.min()),median_margin_m=float(d.median()),max_margin_m=float(d.max()),fraction_mr_lower_mean=float(np.mean(d>0))))
    # versus best baseline at each shift
    piv=det.pivot_table(index=['radius_m','angle_deg'],columns='method',values='mean_error_m')
    bestbase=piv[base_methods].min(axis=1); d=bestbase-piv[MR]
    rows.append(dict(site=site,baseline='best_conventional_at_each_shift',n_shifts=len(d),min_margin_m=float(d.min()),median_margin_m=float(d.median()),max_margin_m=float(d.max()),fraction_mr_lower_mean=float(np.mean(d>0))))
    return pd.DataFrame(rows), det


def main():
    # Site B: paired 200 stress outputs in native local frame.
    b=pd.read_csv(ROOT/'results'/'raw200_architecture_controlled_all.csv')
    qb=np.array([348.92700212019815,0.23213400035643872])
    sb,_=summarize_site('SiteB',b,'sector_estimator',qb)
    # Site A: paired 40 field-derived stress.
    a=pd.read_csv(ROOT/'site_a_final_real_outlier'/'results'/'primary'/'confirmatory_realdev40_trials.csv')
    qa=site_a_qgt(); sa,_=summarize_site('SiteA',a,'loss',qa)
    # Site C: paired 40 field-derived stress.
    c=pd.read_csv(ROOT/'site_c_joint_real_env'/'results'/'confirmatory_fullsearch_40_trials.csv')
    qc=site_c_qgt(); sc,_=summarize_site('SiteC',c,'loss',qc)
    summary=pd.concat([sb,sa,sc],ignore_index=True)
    summary.to_csv(OUT/'gt_reference_perturbation_summary.csv',index=False)
    pd.DataFrame([{'site':'SiteA','qgt_x_m':qa[0],'qgt_y_m':qa[1]}, {'site':'SiteB','qgt_x_m':qb[0],'qgt_y_m':qb[1]}, {'site':'SiteC','qgt_x_m':qc[0],'qgt_y_m':qc[1]}]).to_csv(OUT/'gt_reference_local_coordinates.csv',index=False)
    print(summary.to_string(index=False))

if __name__=='__main__': main()
