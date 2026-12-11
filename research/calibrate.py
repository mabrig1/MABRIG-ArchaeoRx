"""Single-date Bayesian grid calibration; independent Gaussian error and uniform calendar-age prior."""
import argparse, hashlib, json, pathlib, urllib.request
import numpy as np
import pandas as pd
CURVES={"intcal20":("https://www.intcal.org/curves/intcal20.14c","974a66649f2ac8a53e6c99e256b019ac6982f999b12dcf7193162d4c1c09168e"),"shcal20":("https://www.intcal.org/curves/shcal20.14c","e974a66649f2ac8a53e6c99e256b019ac6982f999b12dcf7193162d4c1c09168e")}
CURVES["shcal20"]=(CURVES["shcal20"][0],"e214d987bc4dbddfbc91c0aca4573a71db22a17c93d8bc55fa609bb58ae39b0d")
def load_curve(name,dir):
    url,sha=CURVES[name]; p=dir/(name+".14c")
    if not p.exists():urllib.request.urlretrieve(url,p)
    if hashlib.sha256(p.read_bytes()).hexdigest()!=sha:raise ValueError("Curve checksum mismatch")
    a=np.loadtxt(p,delimiter=",",comments="#",usecols=(0,1,2));a=a[np.argsort(a[:,0])]
    if np.any(np.diff(a[:,0])<=0) or np.any(a[:,2]<=0):raise ValueError("Invalid curve")
    return a
def calibrate(age,error,curve,step=1):
    if not np.isfinite(age) or not np.isfinite(error) or age<0 or error<=0:raise ValueError("Invalid date")
    t=np.arange(curve[0,0],curve[-1,0]+1,step)
    mu=np.interp(t,curve[:,0],curve[:,1]); sd=np.interp(t,curve[:,0],curve[:,2]); v=error**2+sd**2
    logp=-.5*((age-mu)**2/v+np.log(v))
    p=np.exp(logp-logp.max());p/=p.sum();cdf=np.cumsum(p)
    q=lambda x:int(t[np.searchsorted(cdf,x)])
    ix=np.argsort(-p);sel=np.zeros(len(t),dtype=bool);sel[ix[:np.searchsorted(np.cumsum(p[ix]),.954)+1]]=True
    starts=np.flatnonzero(sel & ~np.r_[False,sel[:-1]]); ends=np.flatnonzero(sel & ~np.r_[sel[1:],False])
    return {"median_cal_bp":q(.5),"equal_tail_95_4":[q(.023),q(.977)],"hpd_95_4":[{"younger":int(t[a]),"older":int(t[b]),"mass":round(float(p[a:b+1].sum()),6)} for a,b in zip(starts,ends)],"mass_older_than_11700":round(float(p[t>=11700].sum()),8),"mass_older_than_16300":round(float(p[t>=16300].sum()),8),"normalization":float(p.sum()),"edge_mass":float(p[:10].sum()+p[-10:].sum()),"density_100yr":[{"cal_bp":int(a+50),"mass":round(float(p[(t>=a)&(t<a+100)].sum()),8)} for a in range(0,55001,100) if p[(t>=a)&(t<a+100)].sum()>1e-6]}
def main():
    p=argparse.ArgumentParser();p.add_argument("--input",type=pathlib.Path,required=True);p.add_argument("--curves",type=pathlib.Path,default=pathlib.Path("."));p.add_argument("--output",type=pathlib.Path,default=pathlib.Path("chronology-audit.json"));a=p.parse_args()
    sha=hashlib.sha256(a.input.read_bytes()).hexdigest()
    if sha!="5c92b7ae96959bc2924409cf66a8919aac955a4abac5545fad26f3fb209eca0c":raise ValueError("Unexpected p3k14c release")
    df=pd.read_csv(a.input,low_memory=False);n=df[df.Country.astype(str).str.strip().str.lower().isin(["nigeria","ng","nga"])]
    charcoal=n[n.Material.astype(str).str.strip().str.lower().eq("charcoal") & (n.Age>=0) & (n.Error>0)]
    target=charcoal[charcoal.LabID=="I-1753"];assert len(target)==1
    age,error=map(float,target[["Age","Error"]].iloc[0]);assert (age,error)==(11200,200)
    curves={k:load_curve(k,a.curves) for k in CURVES}
    benchmark={k:calibrate(age,error,c) for k,c in curves.items()}
    # batch sensitivity for explicitly labelled charcoal only, no independence or occupation claims.
    bycurve={}
    for k,c in curves.items():
        vals=[calibrate(float(r.Age),float(r.Error),c) for r in charcoal.itertuples()]
        bycurve[k]={"n":len(vals),"median_of_sample_medians_cal_bp":float(np.median([v["median_cal_bp"] for v in vals])),"oldest_sample_median_cal_bp":max(v["median_cal_bp"] for v in vals),"n_mass_older_than_11700_gt_0_5":sum(v["mass_older_than_11700"]>.5 for v in vals)}
    step5=calibrate(age,error,curves["intcal20"],5)
    assert abs(step5["median_cal_bp"]-benchmark["intcal20"]["median_cal_bp"])<=5
    assert all(abs(x["normalization"]-1)<1e-10 for x in benchmark.values())
    out={"version":"2.7","retrieved_date":"2026-12-11","dataset_sha256":sha,"dataset_url":"https://www.p3k14c.org/data/p3k14c_2022.06.csv","nigeria_rows":len(n),"charcoal_rows":len(charcoal),"excluded_rows":len(n)-len(charcoal),"curves":{k:{"url":v[0],"sha256":v[1]} for k,v in CURVES.items()},"benchmark":{"lab_id":"I-1753","age_bp":age,"error_bp":error,"material":"charcoal associated with Iwo Eleru burial, not directly dated bone","source":"https://doi.org/10.1371/journal.pone.0024024","scenarios":benchmark},"batch":bycurve,"grid_check":{"intcal20_median_1yr":benchmark["intcal20"]["median_cal_bp"],"intcal20_median_5yr":step5["median_cal_bp"]},"warning":"Conditional on terrestrial atmospheric calibration, Gaussian independent measurement and curve uncertainty, uniform calendar-age prior, and zero reservoir/old-wood offset. SHCal20 is a sensitivity scenario, not a recommendation for Nigeria. No stratigraphic Bayesian sequence, independent package validation, direct fossil age inference, or occupation-count inference."}
    a.output.write_text(json.dumps(out,indent=2));print(json.dumps(out))
if __name__=="__main__":main()

