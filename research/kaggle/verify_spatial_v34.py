"""V3.4: verify V3.3 prediction files against the regional cache; generate descriptive diagnostics.
No global data download; no new model training in this module."""
from pathlib import Path
import json, hashlib, io, zipfile
import numpy as np
import pandas as pd

MODELS=["persistence","drift","ridge_ar4","amazon/chronos-3-mini","amazon/chronos-3-small","google/timesfm-2.5-200m-pytorch"]
VARS=["temperature","precipitation"]
REVISIONS={"amazon/chronos-3-mini":"5cb6b99d5bc3d8c2817dd54045e683835aba4746","amazon/chronos-3-small":"807c03969daac1d7048aa2af2b7dadcee11d4747","google/timesfm-2.5-200m-pytorch":"1d952420fba87f3c6dee4f240de0f1a0fbc790e3"}
KEY=["model","variable","cell","fold","lead"]
def sha(b):return hashlib.sha256(b).hexdigest()
def locate():
    roots=[Path("/kaggle/working"),Path("/kaggle/input")]
    needed=["spatial_predictions.csv.gz","benchmark_manifest.json","spatial_metrics.csv","grid_cell_metrics.csv"]
    found=[]
    for root in roots:
        if not root.exists():continue
        for p in root.rglob(needed[0]):
            if all((p.parent/n).is_file() for n in needed):
                found.append((str(p.parent),{n:(p.parent/n).read_bytes() for n in needed}))
        for p in root.rglob("ArchaeoRx_V33_Scientific_Results.zip"):
            with zipfile.ZipFile(p) as z:
                matches={n:[k for k in z.namelist() if Path(k).name==n] for n in needed}
                if all(len(v)==1 for v in matches.values()):
                    assert all(z.getinfo(v[0]).file_size<100_000_000 for v in matches.values())
                    found.append((str(p),{n:z.read(v[0]) for n,v in matches.items()}))
    if not found:return None
    assert len({tuple(sha(d[n]) for n in needed) for _,d in found})==1,"Different prediction archives found; attach only intended run."
    return found[0]

def verify(f,manifest,x,a,b,region_hash,provenance_hash):
    assert manifest["rows"]==43776 and manifest["expected_rows"]==43776
    assert manifest["regional_sha256"]==region_hash and manifest["source_manifest_sha256"]==provenance_hash
    assert manifest["folds"]==3 and manifest["horizon"]==4
    assert manifest["segment_raw"]==[float(x["time"][a]),float(x["time"][b-1])]
    assert manifest["step_raw"]==float(x["time"][a+1]-x["time"][a])
    st=manifest["models"]
    assert len(st)==6 and {r["model"] for r in st}==set(MODELS)
    assert all(r["status"]=="passed" and r.get("revision")==REVISIONS.get(r["model"]) for r in st)
    assert len(f)==43776 and not f.duplicated(KEY).any()
    expected=pd.MultiIndex.from_product([MODELS,VARS,range(304),range(1,4),range(1,5)],names=KEY)
    got=pd.MultiIndex.from_frame(f[KEY])
    assert len(expected.difference(got))==0 and len(got.difference(expected))==0
    numeric=["cell","fold","lead","latitude","longitude","time_raw","observed","prediction","seconds_amortized"]
    assert np.isfinite(f[numeric]).all().all() and (f.seconds_amortized>=0).all()
    c=f.cell.to_numpy(int);fold=f.fold.to_numpy(int);lead=f.lead.to_numpy(int)
    idx=b-4*(4-fold)+lead-1
    np.testing.assert_allclose(f.time_raw,x["time"][idx],rtol=0,atol=1e-8)
    np.testing.assert_allclose(f.latitude,x["latitude"][c],rtol=0,atol=1e-7)
    np.testing.assert_allclose(f.longitude,x["longitude"][c],rtol=0,atol=1e-7)
    for v in VARS:
        mask=f.variable==v
        np.testing.assert_allclose(f.loc[mask,"observed"],x[v+"_annual"][idx[mask],c[mask]],rtol=1e-10,atol=1e-8)
    d=f.copy();d["error"]=d.prediction-d.observed
    d["abs_error"]=d.error.abs();d["sq_error"]=d.error**2
    d["weight"]=x["weights"][c].astype(float)
    # Fixed 2-degree rectangular blocks for descriptive sensitivity only.
    d["block"]=np.floor(d.latitude/2).astype(int).astype(str)+":"+np.floor(d.longitude/2).astype(int).astype(str)
    return d

def metrics(d,keys):
    s=d.groupby(keys,sort=True).agg(n=("error","size"),mae=("abs_error","mean"),mse=("sq_error","mean"),bias=("error","mean")).reset_index()
    s["rmse"]=np.sqrt(s.pop("mse"))
    return s
def check_saved(actual,reported,keys):
    q=actual.merge(reported,on=keys,suffixes=("_new","_saved"),validate="one_to_one")
    assert len(q)==len(actual)==len(reported)
    for k in ["n","mae","rmse","bias"]:
        np.testing.assert_allclose(q[k+"_new"],q[k+"_saved"],rtol=1e-10,atol=1e-8)
def diagnostics(d):
    overall=metrics(d,["model","variable"])
    cell=metrics(d,["model","variable","cell","latitude","longitude"])
    fold=metrics(d,["model","variable","fold"])
    blocks=metrics(d,["model","variable","block"])
    best=cell.groupby(["variable","cell"]).mae.transform("min")
    wins=cell.loc[np.isclose(cell.mae,best,rtol=0,atol=1e-9)].copy()
    wins["tie_size"]=wins.groupby(["variable","cell"]).model.transform("size")
    wins["fractional_win"]=1/wins.tie_size
    win_count=wins.groupby(["variable","model"]).agg(fractional_wins=("fractional_win","sum"),tied_or_sole_wins=("cell","size")).reset_index()
    # Aggregate the same grid forecasts first, then evaluate national errors.
    tmp=d.assign(wo=d.observed*d.weight,wp=d.prediction*d.weight)
    agg=tmp.groupby(["model","variable","fold","lead","time_raw"]).agg(wo=("wo","sum"),wp=("wp","sum"),w=("weight","sum")).reset_index()
    agg["observed"]=agg.wo/agg.w;agg["prediction"]=agg.wp/agg.w
    agg["error"]=agg.prediction-agg.observed;agg["abs_error"]=agg.error.abs();agg["sq_error"]=agg.error**2
    national=metrics(agg,["model","variable"])
    weighted=tmp.assign(wa=d.abs_error*d.weight,ws=d.sq_error*d.weight,we=d.error*d.weight).groupby(["model","variable"]).agg(w=("weight","sum"),wa=("wa","sum"),ws=("ws","sum"),we=("we","sum")).reset_index()
    weighted["mae"]=weighted.wa/weighted.w;weighted["rmse"]=np.sqrt(weighted.ws/weighted.w);weighted["bias"]=weighted.we/weighted.w
    weighted=weighted[["model","variable","mae","rmse","bias"]]
    # Leave one temporal fold or spatial block out. No inferential p-values.
    parts=[]
    for field in ["fold","block"]:
        for omit in sorted(d[field].unique()):
            q=metrics(d[d[field]!=omit],["model","variable"])
            q["omitted_type"]=field;q["omitted"]=str(omit)
            parts.append(q)
    sensitivity=pd.concat(parts,ignore_index=True)
    sensitivity["mae_rank"]=sensitivity.groupby(["variable","omitted_type","omitted"]).mae.rank(method="min")
    return {"overall_metrics":overall,"grid_cell_metrics":cell,"fold_metrics":fold,"spatial_block_metrics":blocks,"cell_winners":wins,"winner_counts":win_count,"aggregated_grid_forecast_metrics":national,"area_weighted_pooled_metrics":weighted,"leave_one_out_sensitivity":sensitivity}

def plots(results,x,out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    palette=dict(zip(MODELS,plt.get_cmap("tab10").colors[:6]))
    for v in VARS:
        f=results["cell_winners"];f=f[f.variable==v]
        fig,ax=plt.subplots(figsize=(8,8))
        for name in MODELS:
            p=f[(f.model==name)&(f.tie_size==1)]
            ax.scatter(p.longitude,p.latitude,c=[palette[name]],s=23,marker="s",label=name)
        p=f[f.tie_size>1].drop_duplicates("cell")
        if len(p):ax.scatter(p.longitude,p.latitude,c="gray",s=23,marker="s",label="tie")
        ax.set(xlabel="Longitude (°E)",ylabel="Latitude (°N)",title=f"Nigeria: lowest grid-cell MAE | {v}")
        ax.set_aspect("equal");ax.legend(fontsize=7,loc="upper left",bbox_to_anchor=(1.02,1));fig.tight_layout()
        fig.savefig(out/f"winner_map_{v}.png",dpi=180,bbox_inches="tight");plt.close(fig)
        arr=x[v+"_annual"];w=x["weights"].astype(float);avg=np.average(arr,axis=1,weights=w)
        fig,ax=plt.subplots(figsize=(10,4));ax.plot(x["time"],avg)
        ax.set(xlabel="Source time (years since present)",ylabel="°C" if v=="temperature" else "mm/year",title=f"Modeled Nigeria climate: {v}")
        fig.tight_layout();fig.savefig(out/f"climate_{v}.png",dpi=180);plt.close(fig)

def run():
    import requests
    found=locate()
    if found is None:
        print("No saved V3.3 predictions found. Recreating V3.3 from permanent regional cache (no global download).",flush=True)
    url="https://raw.githubusercontent.com/mabrig1/MABRIG-ArchaeoRx/80e1c33fc7f1319aa0326a534b2482294c7559c0/research/kaggle/spatial_benchmark_v33.py"
    r=requests.get(url,timeout=60);r.raise_for_status();ns={"__name__":"v33_reference"};exec(r.text,ns)
    x,m,_,ph=ns["load_cache"]();a,b=ns["validate"](x)
    if found is None:
        ns["main"]();found=locate()
    assert found is not None,"No prediction archive available after execution"
    source,files=found
    f=pd.read_csv(io.BytesIO(files["spatial_predictions.csv.gz"]),compression="gzip")
    manifest=json.loads(files["benchmark_manifest.json"])
    d=verify(f,manifest,x,a,b,m["regional_sha256"],ph)
    results=diagnostics(d)
    check_saved(results["overall_metrics"],pd.read_csv(io.BytesIO(files["spatial_metrics.csv"])),["model","variable"])
    check_saved(results["grid_cell_metrics"],pd.read_csv(io.BytesIO(files["grid_cell_metrics.csv"])),["model","variable","cell","latitude","longitude"])
    out=Path("/kaggle/working/ArchaeoRx_V34_Verified");out.mkdir(exist_ok=True)
    # Preserve exact original outputs alongside derived results in the saved version.
    raw=out/"verified_v33_source";raw.mkdir(exist_ok=True)
    for k,v in files.items():(raw/k).write_bytes(v)
    for k,v in results.items():v.to_csv(out/(k+".csv"),index=False)
    plots(results,x,out)
    report={"version":"3.4","status":"verified","rows":len(d),"models":len(MODELS),"grid_cells":304,"source":source,"regional_sha256":m["regional_sha256"],"input_hashes":{k:sha(v) for k,v in files.items()},"output_hashes":{str(p.relative_to(out)):sha(p.read_bytes()) for p in sorted(out.rglob("*")) if p.is_file() and p.name!="verification.json"},"spatial_blocks":int(d.block.nunique()),"scope":"Descriptive evaluation of modeled climate. Correlated spatial and temporal errors; no independent proxy validation, significance, or occupation inference. Rank sensitivity is leave-one-block/fold out, not retraining. Aggregating grid forecasts is distinct from predicting national means."}
    (out/"verification.json").write_text(json.dumps(report,indent=2))
    print("V3.4 VERIFIED:",len(d),"predictions; saved aggregates independently recomputed.")
    print(results["overall_metrics"].to_string(index=False))
    print("GRID WIN COUNTS:\n",results["winner_counts"].to_string(index=False))
    print("AGGREGATED GRID FORECASTS:\n",results["aggregated_grid_forecast_metrics"].to_string(index=False))
    print("OUTPUTS:",out,flush=True)
if __name__=="__main__":run()
