"""ArchaeoRx V3.1.1: recover cached monthly climate data, then evaluate models.
No climate download. Only run in the existing Kaggle session.
"""
import json, hashlib, time, sys, subprocess, gc
from pathlib import Path
import numpy as np
import pandas as pd
from shapely.geometry import Point
from shapely.prepared import prep

def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()

def extract(ds,geom):
    assert ds.sizes['month']==12 and np.array_equal(ds.month.values,np.arange(1,13))
    assert ds.temperature.attrs['units'].lower()=='degrees celsius'
    assert ds.precipitation.attrs['units'].lower()=='millimetres per month'
    x0,y0,x1,y1=geom.bounds
    yi=np.flatnonzero((ds.latitude.values>=y0)&(ds.latitude.values<=y1))
    xi=np.flatnonzero((ds.longitude.values>=x0)&(ds.longitude.values<=x1))
    assert len(yi)>1 and len(xi)>1
    sub=ds[['temperature','precipitation']].isel(latitude=yi,longitude=xi)
    ys,xs=sub.latitude.values,sub.longitude.values
    assert np.allclose(np.abs(np.diff(ys)),.5) and np.allclose(np.abs(np.diff(xs)),.5)
    poly=prep(geom)
    mask=np.array([[poly.covers(Point(float(x),float(y))) for x in xs] for y in ys])
    assert mask.any()
    weights=np.cos(np.deg2rad(ys.astype(float)))[:,None]*mask
    t=sub.temperature.transpose('time','month','latitude','longitude').values.astype(float)
    p=sub.precipitation.transpose('time','month','latitude','longitude').values.astype(float)
    valid=np.isfinite(t).all(axis=1)&np.isfinite(p).all(axis=1)&(p>=0).all(axis=1)&mask[None,:,:]
    # Same valid spatial support at all time points and for both variables.
    common=valid.all(axis=0)
    coverage=float(weights[common].sum()/weights.sum())
    assert coverage>=.95, f'Common spatial coverage {coverage:.4f} < 95%; investigate missingness'
    w=weights*common
    annual={'temperature':t.mean(axis=1),'precipitation':p.sum(axis=1)}
    frames={}
    times=np.asarray(sub.time.values,float)
    assert np.isfinite(times).all() and np.all(np.diff(times)>0)
    for key,v in annual.items():
        means=(np.where(common[None,:,:],v,0)*w).sum(axis=(1,2))/w.sum()
        assert np.isfinite(means).all()
        frames[key]=pd.DataFrame({'time_raw':times,'weighted_mean':means,'weighted_coverage':coverage})
    return frames,{'grid_cells':int(mask.sum()),'common_cells':int(common.sum()),'weighted_coverage':coverage,'time_attrs':dict(ds.time.attrs),'temperature_units':'degrees Celsius (equal-month mean)','precipitation_units':'mm/year (sum of monthly totals)'}

def run(ds,geom,nc,boundary_path,meta,run_models=True):
    import torch
    from sklearn.linear_model import Ridge
    root=Path('/kaggle/working/archaeorx_v311');root.mkdir(parents=True,exist_ok=True)
    assert Path(nc).is_file() and Path(boundary_path).is_file()
    climate=sha(nc)
    assert climate=='bae5d4839296fdf51a65dec5782f617a09bbe4c9e6a638da7f5fa6a488628dd9','Unexpected climate source checksum'
    frames,info=extract(ds,geom)
    import matplotlib.pyplot as plt
    for k,f in frames.items():
        f.to_csv(root/f'{k}_nigeria.csv',index=False)
        ax=f.plot(x='time_raw',y='weighted_mean',legend=False,title=f'Nigeria | {k} | Beyer2020')
        ax.set_ylabel(info[k+'_units']);ax.set_xlabel('Original time coordinate')
        ax.figure.tight_layout();ax.figure.savefig(root/f'{k}_nigeria.png',dpi=150);plt.show();plt.close(ax.figure)
    manifest={'version':'3.1.1','status':'computed','climate_sha256':climate,'boundary_sha256':sha(boundary_path),'boundary_id':meta.get('boundaryID'),'boundary_url':meta.get('gjDownloadURL'),'method':'Complete 12 months; equal-month temperature mean and sum of precipitation totals; cell-center modern Nigeria boundary; cosine latitude weights; fixed complete-case spatial support.',**info,'gpu_available':torch.cuda.is_available(),'gpu_names':[torch.cuda.get_device_name(i) for i in range(torch.cuda.device_count())],'output_sha256':{f'{k}_nigeria.csv':sha(root/f'{k}_nigeria.csv') for k in frames}}
    (root/'research_manifest.json').write_text(json.dumps(manifest,indent=2,default=str))
    print('CLIMATE EXTRACTION PASSED:',info,flush=True)
    t=frames['temperature'].time_raw.to_numpy();d=np.diff(t)
    cuts=[0]+[i for i in range(1,len(d)) if not np.isclose(d[i],d[i-1])]+[len(d)]
    a,b=max(zip(cuts[:-1],cuts[1:]),key=lambda r:r[1]-r[0]);b+=1
    assert b-a>=28 and np.allclose(np.diff(t[a:b]),d[a]),'Insufficient regular segment; no interpolation'
    records=[];statuses=[];device='cuda:0' if torch.cuda.is_available() else 'cpu'
    def evaluate(name,predict):
        staged=[]
        for k,f in frames.items():
            y=f.weighted_mean.to_numpy()[a:b]
            for fold in range(3):
                end=len(y)-4*(3-fold);ctx=y[:end].copy()
                if torch.cuda.is_available():torch.cuda.synchronize()
                start=time.perf_counter()
                pred=np.asarray(predict(ctx),float).reshape(-1)
                if torch.cuda.is_available():torch.cuda.synchronize()
                elapsed=time.perf_counter()-start
                assert pred.shape==(4,) and np.isfinite(pred).all()
                for j in range(4):staged.append({'model':name,'variable':k,'fold':fold+1,'lead':j+1,'time_raw':float(t[a+end+j]),'observed':y[end+j],'prediction':pred[j],'seconds':elapsed/4})
        records.extend(staged)
    def ridge(y):
        m=y.mean();s=y.std() or 1.;z=list((y-m)/s)
        r=Ridge(alpha=1).fit(np.array([z[i-4:i] for i in range(4,len(z))]),z[4:])
        pred=[]
        for _ in range(4):
            v=float(r.predict(np.array(z[-4:])[None,:])[0]);z.append(v);pred.append(v*s+m)
        return pred
    def save():
        f=pd.DataFrame(records);f['error']=f.prediction-f.observed
        f.to_csv(root/'model_predictions.csv',index=False)
        scores=f.groupby(['model','variable']).error.agg(mae=lambda x:x.abs().mean(),rmse=lambda x:np.sqrt((x*x).mean()),bias='mean').reset_index()
        scores.to_csv(root/'model_metrics.csv',index=False)
        (root/'benchmark_manifest.json').write_text(json.dumps({'models':statuses,'device_requested':device,'segment_raw':[float(t[a]),float(t[b-1])],'step_raw':float(d[a]),'folds':3,'horizon':4,'source_manifest_sha256':sha(root/'research_manifest.json'),'scope':'Held-out modeled climate, not independent proxy observations; zero-shot foundation models; same fixed spatial support; no archaeology inference.','status':'completed' if len(statuses)==6 and all(s['status']=='passed' for s in statuses) else 'partial'},indent=2))
        print(scores.to_string(index=False),flush=True)
    for name,fn in [('persistence',lambda y:np.repeat(y[-1],4)),('drift',lambda y:y[-1]+np.arange(1,5)*(y[-1]-y[0])/(len(y)-1)),('ridge_ar4',ridge)]:
        evaluate(name,fn);statuses.append({'model':name,'status':'passed','device':'cpu'})
    save()
    if not run_models:return
    for package,names in [('chronos-forecasting>=3.0,<4',['amazon/chronos-3-mini','amazon/chronos-3-small']),('timesfm[torch]==2.0.2',['google/timesfm-2.5-200m-pytorch'])]:
        try:subprocess.run([sys.executable,'-m','pip','install','-q',package],check=True,timeout=300)
        except Exception as exc:
            statuses.extend({'model':n,'status':'unavailable','error':str(exc)[:500]} for n in names);save();continue
        for name in names:
            model=None;revision=None
            try:
                from huggingface_hub import HfApi
                revision=HfApi().model_info(name).sha;assert revision
                if name.startswith('amazon/'):
                    from chronos import Chronos3Pipeline
                    model=Chronos3Pipeline.from_pretrained(name,device_map=device,revision=revision)
                    def predict(y):
                        x=pd.DataFrame({'id':'s','timestamp':pd.date_range('2000-01-01',periods=len(y),freq='D'),'target':y})
                        r=model.predict_df(x,id_column='id',timestamp_column='timestamp',target='target',prediction_length=4,quantile_levels=[.5]).sort_values('timestamp')
                        cols=[c for c in r.columns if str(c)=='0.5'];assert len(cols)==1
                        return r[cols[0]].to_numpy()
                else:
                    import timesfm
                    model=timesfm.TimesFM_2p5_200M_torch.from_pretrained(name,revision=revision)
                    model.compile(timesfm.ForecastConfig(max_context=256,max_horizon=32,normalize_inputs=True,per_core_batch_size=1,use_continuous_quantile_head=False,infer_is_positive=False))
                    def predict(y):return model.forecast(horizon=4,inputs=[y.astype(np.float32)])[0][0]
                evaluate(name,predict);statuses.append({'model':name,'status':'passed','revision':revision,'device_requested':device})
            except Exception as exc:
                statuses.append({'model':name,'status':'failed','revision':revision,'error':str(exc)[:500]});print(name,str(exc)[:300],flush=True)
            finally:
                del model;gc.collect()
                if torch.cuda.is_available():torch.cuda.empty_cache()
                save()
    print('MODEL STATUSES:',json.dumps(statuses,indent=2),flush=True)
    print('OUTPUTS:',root,flush=True)

