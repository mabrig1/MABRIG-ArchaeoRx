import xarray as xr, numpy as np
from shapely.geometry import box
from recover_climate import extract
coords={'time':np.arange(72)*1000-71000,'month':np.arange(1,13),'latitude':[6.25,6.75],'longitude':[7.25,7.75]}
t=np.broadcast_to(np.arange(1,13)[None,:,None,None],(72,12,2,2)).astype(float)
p=np.full_like(t,10.)
ds=xr.Dataset({'temperature':(('time','month','latitude','longitude'),t,{'units':'degrees celsius'}),'precipitation':(('time','month','latitude','longitude'),p,{'units':'millimetres per month'})},coords=coords)
f,info=extract(ds,box(7,6,8,7))
assert np.allclose(f['temperature'].weighted_mean,6.5)
assert np.allclose(f['precipitation'].weighted_mean,120)
assert info['common_cells']==4 and info['weighted_coverage']==1
ds['precipitation'].values[0,0,0,0]=np.nan
try:extract(ds,box(7,6,8,7))
except AssertionError as e:assert 'coverage' in str(e)
else:raise AssertionError('Missing month must fail coverage gate')
print('PASS: monthly annualization, precipitation summation, fixed mask, missing month rejection')

