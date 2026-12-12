"""ArchaeoRx V3.3 spatial benchmark. Requires regional cache, never downloads global climate data."""
import hashlib, io, json, zipfile, sys, subprocess, gc, time
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import Ridge

SOURCE="bae5d4839296fdf51a65dec5782f617a09bbe4c9e6a638da7f5fa6a488628dd9"
MODELS={"amazon/chronos-3-mini":"5cb6b99d5bc3d8c2817dd54045e683835aba4746","amazon/chronos-3-small":"807c03969daac1d7048aa2af2b7dadcee11d4747","google/timesfm-2.5-200m-pytorch":"1d952420fba87f3c6dee4f240de0f1a0fbc790e3"}
def sha(b):return hashlib.sha256(b).hexdigest()

def load_cache():
    roots=[Path("/kaggle/input"),Path("/kaggle/working")]
    names=["nigeria_climate_120k.npz","provenance.json","nigeria_boundary.geojson"]
    candidates=[]
    for root in roots:
        if not root.exists():continue
        for p in root.rglob(names[0]):
            if all((p.parent/n).is_file() for n in names):
                candidates.append((str(p.parent),{n:(p.parent/n).read_bytes() for n in names}))
        for p in root.rglob("ArchaeoRx_V33_Backup.zip"):
            with zipfile.ZipFile(p) as z:
                paths={n:[k for k in z.namelist() if Path(k).name==n] for n in names}
                if all(len(v)==1 for v in paths.values()):
                    assert all(z.getinfo(v[0]).file_size<100_000_000 for v in paths.values())
                    candidates.append((str(p),{n:z.read(v[0]) for n,v in paths.items()}))
    assert candidates,"Attach the private dataset using Add Input; no regional cache found."
    distinct={tuple(sha(v[n]) for n in names) for _,v in candidates}
    assert len(distinct)==1,"Multiple different caches found; attach only the intended dataset."
    path,data=candidates[0]
    m=json.loads(data[names[1]])
    assert m["source_sha256"]==SOURCE and sha(data[names[0]])==m["regional_sha256"] and sha(data[names[2]])==m["boundary_sha256"]
    with np.load(io.BytesIO(data[names[0]]),allow_pickle=False) as d:
        x={k:d[k] for k in d.files}
    return x,m,path,sha(data[names[1]])

def validate(x):
    t=x["time"].astype(float)
    assert t.shape==(72,) and t[0]==-120000 and t[-1]==0 and np.all(np.diff(t)>0)
    assert np.array_equal(x["month"],np.arange(1,13))
    for k in ("temperature","precipitation"):
        mo=x[k+"_monthly"];ann=x[k+"_annual"]
        assert mo.shape==(72,12,304) and ann.shape==(72,304) and np.isfinite(mo).all() and np.isfinite(ann).all()
        expected=mo.mean(axis=1,dtype=np.float64) if k=="temperature" else mo.sum(axis=1,dtype=np.float64)
        np.testing.assert_allclose(ann,expected,rtol=1e-9,atol=1e-9)
    assert (x["precipitation_monthly"]>=0).all()
    lat=x["latitude"];lon=x["longitude"]
    assert lat.shape==lon.shape==(304,) and np.isfinite(lat).all() and np.isfinite(lon).all() and len(set(zip(lat,lon)))==304
    assert np.allclose(x["weights"],np.cos(np.deg2rad(lat)))
    d=np.diff(t);cuts=[0]+[i for i in range(1,len(d)) if not np.isclose(d[i],d[i-1])]+[len(d)]
    a,b=max(zip(cuts[:-1],cuts[1:]),key=lambda q:q[1]-q[0]);b+=1
    assert b-a>=28 and np.allclose(np.diff(t[a:b]),d[a])
    return a,b

def ridge(y):
    m=y.mean();s=y.std() or 1.;z=list((y-m)/s)
    r=Ridge(alpha=1).fit(np.array([z[i-4:i] for i in range(4,len(z))]),z[4:])
    p=[]
    for _ in range(4):
        v=float(r.predict(np.array(z[-4:])[None,:])[0]);z.append(v);p.append(v*s+m)
    return p

def simple_batch(fn):return lambda y:np.asarray([fn(z) for z in y])

def evaluate(x,a,b,name,predict,batch=32):
    rows=[];n=b-a
    for variable in ("temperature","precipitation"):
        y=x[variable+"_annual"][a:b].T
        for fold in range(3):
            end=n-4*(3-fold)
            for start in range(0,304,batch):
                stop=min(start+batch,304);ctx=y[start:stop,:end].copy()
                begin=time.perf_counter()
                p=np.asarray(predict(ctx),dtype=float)
                elapsed=time.perf_counter()-begin
                assert p.shape==(stop-start,4) and np.isfinite(p).all(),f"{name}: invalid batch output {p.shape}"
                for i,c in enumerate(range(start,stop)):
                    for j in range(4):
                        rows.append((name,variable,c,float(x["latitude"][c]),float(x["longitude"][c]),fold+1,j+1,float(x["time"][a+end+j]),float(y[c,end+j]),float(p[i,j]),elapsed/(4*(stop-start))))
    f=pd.DataFrame(rows,columns=["model","variable","cell","latitude","longitude","fold","lead","time_raw","observed","prediction","seconds_amortized"])
    assert len(f)==7296 and not f.duplicated(["model","variable","cell","fold","lead"]).any()
    return f

def metrics(f,group):
    d=f.assign(error=f.prediction-f.observed)
    return d.groupby(group).error.agg(n="size",mae=lambda x:x.abs().mean(),rmse=lambda x:np.sqrt((x*x).mean()),bias="mean").reset_index()

def main():
    import torch
    x,m,path,manifest_hash=load_cache();a,b=validate(x)
    print("REGIONAL CACHE VERIFIED:",path,flush=True)
    print("GPU:",[torch.cuda.get_device_name(i) for i in range(torch.cuda.device_count())],flush=True)
    out=Path("/kaggle/working/ArchaeoRx_V33_Results");out.mkdir(exist_ok=True)
    frames=[];statuses=[]
    def save():
        if frames:
            f=pd.concat(frames,ignore_index=True)
            f.to_csv(out/"spatial_predictions.csv.gz",index=False,compression="gzip")
            metrics(f,["model","variable"]).to_csv(out/"spatial_metrics.csv",index=False)
            metrics(f,["model","variable","cell","latitude","longitude"]).to_csv(out/"grid_cell_metrics.csv",index=False)
            print(metrics(f,["model","variable"]).to_string(index=False),flush=True)
        (out/"benchmark_manifest.json").write_text(json.dumps({"version":"3.3","source_manifest_sha256":manifest_hash,"regional_sha256":m["regional_sha256"],"source_path":path,"segment_raw":[float(x["time"][a]),float(x["time"][b-1])],"step_raw":float(x["time"][a+1]-x["time"][a]),"folds":3,"horizon":4,"models":statuses,"rows":sum(len(f) for f in frames),"expected_rows":43776,"scope":"Retrospective prediction of modeled climate on spatially correlated grid cells, not independent climate observations or archaeological evidence; per-cell series, not a spatially joint model; zero-shot foundation models."},indent=2))
    def attempt(name,fn,revision=None):
        try:
            frames.append(evaluate(x,a,b,name,fn));statuses.append(dict(model=name,status="passed",revision=revision))
        except Exception as e:statuses.append(dict(model=name,status="failed",revision=revision,error=str(e)[:500]))
        save()
    for name,fn in [("persistence",lambda y:np.repeat(y[-1],4)),("drift",lambda y:y[-1]+np.arange(1,5)*(y[-1]-y[0])/(len(y)-1)),("ridge_ar4",ridge)]:
        attempt(name,simple_batch(fn))
    if not torch.cuda.is_available():print("GPU unavailable; baselines saved. Enable GPU for AI models.");return
    try:
        from kaggle_secrets import UserSecretsClient
        import os
        os.environ["HF_TOKEN"]=UserSecretsClient().get_secret("HF_TOKEN")
    except Exception:print("HF token unavailable; public weights may still work.")
    for package,names in [("chronos-forecasting>=3.0,<4",list(MODELS)[:2]),("timesfm[torch]==2.0.2",list(MODELS)[2:])]:
        try:subprocess.run([sys.executable,"-m","pip","install","-q",package],check=True,timeout=300)
        except Exception as e:
            statuses.extend(dict(model=n,status="unavailable",error=str(e)[:500]) for n in names);save();continue
        for name in names:
            model=None
            try:
                revision=MODELS[name]
                if name.startswith("amazon/"):
                    from chronos import Chronos3Pipeline
                    model=Chronos3Pipeline.from_pretrained(name,revision=revision,device_map="cuda:0")
                    def predict(y):
                        xdf=pd.concat([pd.DataFrame({"id":str(i),"timestamp":pd.date_range("2000-01-01",periods=len(z),freq="D"),"target":z}) for i,z in enumerate(y)],ignore_index=True)
                        r=model.predict_df(xdf,id_column="id",timestamp_column="timestamp",target="target",prediction_length=4,quantile_levels=[.5])
                        cols=[c for c in r.columns if str(c)=="0.5"];assert len(cols)==1
                        return np.stack([r[r.id.astype(str)==str(i)].sort_values("timestamp")[cols[0]].to_numpy() for i in range(len(y))])
                else:
                    import timesfm
                    model=timesfm.TimesFM_2p5_200M_torch.from_pretrained(name,revision=revision)
                    model.compile(timesfm.ForecastConfig(max_context=256,max_horizon=32,normalize_inputs=True,per_core_batch_size=1,use_continuous_quantile_head=False,infer_is_positive=False))
                    def predict(y):return model.forecast(horizon=4,inputs=[z.astype(np.float32) for z in y])[0]
                attempt(name,predict,revision)
            except Exception as e:
                statuses.append(dict(model=name,status="failed",revision=MODELS[name],error=str(e)[:500]));save()
            finally:
                del model;gc.collect();torch.cuda.empty_cache()
    print("SPATIAL MODEL STATUSES:",json.dumps(statuses,indent=2),flush=True)
    print("OUTPUTS:",out,flush=True)

if __name__=="__main__":main()
