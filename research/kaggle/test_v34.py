import numpy as np,pandas as pd
from verify_spatial_v34 import *
t=np.r_[np.arange(-120000,-20000,2000),np.arange(-21000,1,1000)]
a,b=0,51
lat=np.repeat(np.arange(8)*.5+5,38);lon=np.tile(np.arange(38)*.5,8)
x=dict(time=t,latitude=lat,longitude=lon,weights=np.cos(np.deg2rad(lat)))
for v in VARS:x[v+"_annual"]=np.arange(72)[:,None]+np.arange(304)[None,:]*.01
f=pd.MultiIndex.from_product([MODELS,VARS,range(304),range(1,4),range(1,5)],names=KEY).to_frame(index=False)
i=b-4*(4-f.fold)+f.lead-1;c=f.cell.to_numpy()
f["time_raw"]=t[i];f["latitude"]=lat[c];f["longitude"]=lon[c];f["observed"]=x["temperature_annual"][i,c]
f["prediction"]=f.observed+f.model.map({m:j for j,m in enumerate(MODELS)});f["seconds_amortized"]=.001
m=dict(rows=43776,expected_rows=43776,regional_sha256="x",source_manifest_sha256="y",folds=3,horizon=4,segment_raw=[float(t[a]),float(t[b-1])],step_raw=float(t[a+1]-t[a]),models=[dict(model=n,status="passed",revision=REVISIONS.get(n)) for n in MODELS])
d=verify(f,m,x,a,b,"x","y");r=diagnostics(d)
assert len(d)==43776 and r["overall_metrics"].n.sum()==43776
assert len(r["cell_winners"])==608 and set(r["cell_winners"].model)=={"persistence"}
assert (r["aggregated_grid_forecast_metrics"].n==12).all()
check_saved(r["overall_metrics"],r["overall_metrics"],["model","variable"])
bad=f.copy();bad.loc[0,"observed"]+=1
try:verify(bad,m,x,a,b,"x","y")
except AssertionError:pass
else:raise AssertionError("altered observed value accepted")
try:verify(pd.concat([f.iloc[:-1],f.iloc[:1]]),m,x,a,b,"x","y")
except AssertionError:pass
else:raise AssertionError("duplicate accepted")
print("PASS: 43776-key audit, observed-value verification, aggregate metrics, cell winners, duplicate and tamper rejection")
