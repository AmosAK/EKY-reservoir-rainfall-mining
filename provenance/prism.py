"""Provenance: PRISM daily export (earth_engine/eky_prism_drivers.js) -> antecedent rainfall/temperature per station-date.
Inputs (not bundled; recreate with the Earth Engine script): provenance_inputs/EKY_PRISM_daily.csv,
provenance_inputs/EKY_S2_station_timeseries.csv. Output columns are in data/eky_prism_antecedent_by_image.csv."""
import pandas as pd,numpy as np
U='provenance_inputs/'
p=pd.read_csv(U+'EKY_PRISM_daily.csv',parse_dates=['date'])
print(p.shape, p.date.min().date(), p.date.max().date(), 'stations',p.station.nunique())
print('missing per col',p[['ppt','tmean']].isna().sum().to_dict())
cnt=p.groupby('station').size(); print('days per station min/max',cnt.min(),cnt.max())
p=p.sort_values(['station','date'])
out=[]
for s,g in p.groupby('station'):
    g=g.set_index('date').asfreq('D'); g['station']=s; g['lake']=g['lake'].ffill()
    r=g.ppt
    for k in [1,3,7,14,30]: g[f'ppt_{k}d']=r.rolling(k,min_periods=k).sum().shift(1)  # days before image date
    g['ppt_0d']=r
    g['tmean_7d']=g.tmean.rolling(7,min_periods=7).mean()
    g['tmax_7d']=g.tmax.rolling(7,min_periods=7).mean()
    big=(r>=25).astype(int); last=None; ds=[]
    for d,v in zip(g.index,big):
        ds.append((d-last).days if last is not None else np.nan)
        if v: last=d
    g['days_since_25mm']=ds
    out.append(g.reset_index())
P=pd.concat(out)
P.to_csv('data/EKY_PRISM_antecedent.csv',index=False)
# lake-level climate summary
a=p.assign(y=p.date.dt.year).groupby(['lake','y']).ppt.sum().groupby('lake').mean().round(0)
print('mean annual ppt (mm) by lake (2016-2025):'); print(p[p.date.dt.year<=2025].assign(y=lambda d:d.date.dt.year).groupby(['lake','station','y']).ppt.sum().groupby('lake').mean().round(0).to_string())
# join to station S2 time series
ts=pd.read_csv(U+'EKY_S2_station_timeseries.csv')
ts=ts.rename(columns={c:c.replace('_median','') for c in ts.columns})
ts=ts[(ts.B11<=0.03)].copy()
ts['B4n']=ts['B4_count']; ts=ts.sort_values(['station','img_date','B4n'],ascending=[True,True,False]).drop_duplicates(['station','img_date'])
ts['date']=pd.to_datetime(ts.img_date)
J=ts.merge(P.drop(columns=['lake']),on=['station','date'],how='left')
keep=['station','lake','img_date','sensor','tile','cloud_pct','B1','B2','B3','B4','B5','B6','B7','B8','B8A','B11','B12','B4_count','ppt_0d','ppt_1d','ppt_3d','ppt_7d','ppt_14d','ppt_30d','tmean','tmean_7d','tmax_7d','days_since_25mm']
J[keep].to_csv('data/EKY_S2_station_ts_with_climate.csv',index=False)
print('station-date S2 obs after dedupe/QC',len(J),'missing climate',int(J.ppt_7d.isna().sum()))
print(J.groupby('lake').size().to_string())
