import numpy as np
from spatial_benchmark_v33 import validate,evaluate,simple_batch,metrics,ridge
t=np.r_[np.arange(-120000,-20000,2000),np.arange(-21000,1,1000)] # 72 points, overlap? first ends -22000
assert len(t)==72
lat=np.repeat(np.arange(8)*.5+5,38);lon=np.tile(np.arange(38)*.5,8)
mo=np.broadcast_to((np.arange(72)*.1)[:,None,None]+10,(72,12,304)).copy()
x=dict(time=t,month=np.arange(1,13),latitude=lat,longitude=lon,weights=np.cos(np.deg2rad(lat)),temperature_monthly=mo,temperature_annual=mo.mean(1),precipitation_monthly=mo,precipitation_annual=mo.sum(1))
# Construct longest regular segment >=28 from first 50 points.
a,b=validate(x)
f=evaluate(x,a,b,"drift",simple_batch(lambda y:y[-1]+np.arange(1,5)*(y[-1]-y[0])/(len(y)-1)))
assert len(f)==7296 and np.max(np.abs(f.prediction-f.observed))<1e-9
assert metrics(f,["model","variable"]).n.sum()==7296
assert len(ridge(np.arange(40,dtype=float)))==4
print("PASS: synthetic monthly aggregation, temporal split, batched prediction rows, metrics, ridge")
