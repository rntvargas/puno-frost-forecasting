"""Summaries and paired moving-block uncertainty for the Puno forecast replay."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
MODELS = ["ridge", "persistence", "gam", "climatology"]
SCORES = ["mse", "crps", "bs0", "bs2"]
MEASURES = ["rmse", "crps", "bs0", "bs2"]
Z = 1.6448536269514722
KEY = ["station","origin_date","target_date","horizon_days","model"]


def prepare(data):
    assert not data.duplicated(KEY).any()
    paired = data.groupby(KEY[:-1],sort=False)
    assert paired.size().eq(4).all() and paired.observed_tmin_c.nunique().eq(1).all()
    assert set(data.model)==set(MODELS)
    assert (data.target_date-data.origin_date).dt.days.eq(data.horizon_days).all()
    assert data.sigma_c.gt(0).all() and data.target_date.max() == pd.Timestamp("2026-11-29")
    y = data.observed_tmin_c
    data["event0"], data["event2"] = y.le(0), y.le(-2)
    data["mse"] = (data.raw_point_c-y)**2
    data["bias"] = data.raw_point_c-y
    data["crps"] = data.crps_c
    data["bs0"] = (data.prob_frost_0c-data.event0.astype(float))**2
    data["bs2"] = (data.prob_frost_m2c-data.event2.astype(float))**2
    np.testing.assert_allclose(data.bs0,data.brier_0c,atol=1e-12)
    np.testing.assert_allclose(data.mse,data.squared_error_c2,atol=1e-10)
    data["below"] = y < data.calibrated_mean_c-Z*data.sigma_c
    data["above"] = y > data.calibrated_mean_c+Z*data.sigma_c
    data["cover"] = ~(data.below|data.above)
    data["width"] = 2*Z*data.sigma_c
    data["year"] = data.target_date.dt.year
    return data


def summary(frame, keys):
    grouped = frame.groupby(keys,observed=True,sort=True)
    result = grouped[SCORES+["cover","below","above","width","bias","event0","event2"]].mean()
    result.insert(0,"n",grouped.size())
    result.insert(1,"sites",grouped.station.nunique())
    result.rename(columns={"mse":"rmse"},inplace=True)
    result.rmse = np.sqrt(result.rmse)
    return result.reset_index()


def breakdown(data):
    windows = {"all":data,"through_2025":data[data.year<2026],"partial_2026":data[data.year==2026],
               "JJA":data[data.target_date.dt.month.isin([6,7,8])]}
    groups = ["horizon_days","model"]
    pooled, stations, macro = [],[],[]
    for name,frame in windows.items():
        pooled.append(summary(frame,groups).assign(window=name))
        table=summary(frame,groups+["station"])
        stations.append(table.assign(window=name))
        for statistic in ("mean","median"):
            vals=table.groupby(groups)[MEASURES+["cover","below","above","width","bias"]].agg(statistic).reset_index()
            macro.append(vals.assign(window=name,aggregation=statistic))
    for filename,items in [("pooled",pooled),("station",stations),("equal_station",macro)]:
        pd.concat(items,ignore_index=True).to_csv(OUT/(filename+".csv"),index=False)
    for name,frame in [("all",data),("JJA",windows["JJA"])]:
        for label,cols in [("year",["year"]),("site_year",["year","station"])]:
            summary(frame,groups+cols).to_csv(OUT/(label+"_"+name+".csv"),index=False)
    # Fixed set of station-months with data in every year to diagnose composition.
    ridge=data[(data.model=="ridge") & (data.horizon_days==1)].copy()
    ridge["month"]=ridge.target_date.dt.month
    matched=ridge.groupby(["station","month"])["year"].nunique()
    subset=ridge.merge(matched[matched==10].reset_index()[["station","month"]],on=["station","month"])
    cells=summary(subset,["station","year","month"])
    cells.groupby("year")[MEASURES+["cover"]].mean().reset_index().to_csv(OUT/"year_fixed_station_month.csv",index=False)
    cells.to_csv(OUT/"fixed_station_month_cells.csv",index=False)


def bootstrap(data):
    # All sites on the same date move together. Use the same starts for every model/metric.
    rows,coverage=[],[]
    days=pd.date_range("2017-01-01","2026-11-29")
    for h,frame in data.groupby("horizon_days"):
        daily=frame.groupby(["target_date","model"])[SCORES+["cover"]].sum()
        count=frame[frame.model=="ridge"].groupby("target_date").size().reindex(days,fill_value=0)
        arrays=[daily.xs(model,level="model").reindex(days,fill_value=0).to_numpy() for model in MODELS]
        arr=np.column_stack([count,*arrays])
        cumulative=np.vstack([np.zeros(arr.shape[1]),arr.cumsum(axis=0)])
        def metrics(sums):
            values=(sums[:,1:]/sums[:,[0]]).reshape(-1,len(MODELS),5)
            values[:,:,0]=np.sqrt(values[:,:,0])
            return values
        observed=metrics(arr.sum(axis=0)[None,:])[0]
        for L in (7,14,28):
            rng=np.random.default_rng(np.random.SeedSequence([20261129,int(h),L]))
            lengths=np.full(int(np.ceil(len(days)/L)),L)
            lengths[-1]=len(days)-L*(len(lengths)-1)
            draws=[]
            for _ in range(50):
                idx=rng.integers(0,len(days)-L+1,size=(100,len(lengths)))
                draws.append(metrics((cumulative[idx+lengths]-cumulative[idx]).sum(axis=1)))
            sample=np.concatenate(draws)
            for model,other in [(0,1),(2,0)]:
                for j,score in enumerate(MEASURES):
                    low,high=np.quantile(sample[:,model,j]-sample[:,other,j],[.025,.975])
                    rows.append([h,L,5000,MODELS[model],MODELS[other],score,observed[model,j]-observed[other,j],low,high])
            for i,model in enumerate(MODELS):
                low,high=np.quantile(sample[:,i,4],[.025,.975])
                coverage.append([h,L,model,observed[i,4],low,high])
    pd.DataFrame(rows,columns=["days","block","replicates","model","reference","metric","delta","lower","upper"]).to_csv(OUT/"paired_intervals.csv",index=False)
    pd.DataFrame(coverage,columns=["days","block","model","coverage","lower","upper"]).to_csv(OUT/"coverage_intervals.csv",index=False)


def reliability(data):
    pieces=[]
    for event,probability,cut in [("event0","prob_frost_0c",0),("event2","prob_frost_m2c",-2)]:
        p=data[probability]
        assert p.between(0,1).all()
        group=data.assign(bin=np.minimum(np.floor(10*p).astype(int),9)).groupby(["model","horizon_days","bin"])
        points=group.agg(n=(event,"size"),events=(event,"sum"),observed=(event,"mean"),forecast=(probability,"mean")).reset_index()
        pieces.append(points.assign(threshold=cut))
    pd.concat(pieces,ignore_index=True).to_csv(OUT/"reliability.csv",index=False)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("forecast",type=Path)
    args=ap.parse_args()
    OUT.mkdir(exist_ok=True)
    data=prepare(pd.read_csv(args.forecast,parse_dates=["origin_date","target_date"]))
    breakdown(data)
    reliability(data)
    bootstrap(data)

