"""Conditional verification of frozen forecasts and an independent historical scale experiment."""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from evaluate import OUT, Z, prepare

SEASONS = np.array(["DJF", "MAM", "JJA", "SON"])
GROUP = ["model", "horizon_days", "station", "season"]


def seasons(dates):
    return SEASONS[dates.dt.month.to_numpy() % 12 // 3]


def conditional(data):
    data["season"] = seasons(data.target_date)
    data["error"] = data.observed_tmin_c - data.calibrated_mean_c
    data["z"] = data.error / data.sigma_c
    data["out2"] = data.z.abs().gt(2)
    data["out3"] = data.z.abs().gt(3)
    residuals, bins = [], []
    for d in [data, data.assign(season="All")]:
        g = d.groupby(GROUP)
        r = g.agg(n=("error", "size"), mean_error=("error", "mean"), sd_error=("error", "std"),
                  skew=("error", "skew"), excess_kurt=("error", "kurt"), sigma=("sigma_c", "mean"),
                  sd_z=("z", "std"), outside2=("out2", "mean"), outside3=("out3", "mean"),
                  below=("below", "mean"), above=("above", "mean"), coverage=("cover", "mean"))
        q = g.error.quantile([.025,.5,.975]).unstack()
        q.columns = ["q025","median","q975"]
        residuals.append(r.join(q).reset_index())
        for event, prob, threshold in [("event0","prob_frost_0c",0), ("event2","prob_frost_m2c",-2)]:
            b = np.minimum((d[prob]*10).astype(int),9)
            v = d.assign(bin=b).groupby(GROUP+["bin"]).agg(
                n=(event,"size"),events=(event,"sum"),observed=(event,"mean"),forecast=(prob,"mean"))
            bins.append(v.reset_index().assign(threshold=threshold))
    pd.concat(residuals).to_csv(OUT/"conditional_residuals.csv",index=False)
    b = pd.concat(bins,ignore_index=True)
    b.to_csv(OUT/"conditional_reliability_bins.csv",index=False)
    b["gap"] = (b.forecast-b.observed)*b.n
    b["absolute_gap"] = b.gap.abs()
    v = b.groupby(GROUP+["threshold"])[["n","events","absolute_gap","gap"]].sum()
    v["ece"] = v.absolute_gap/v.n
    v["signed_probability_error"] = v.gap/v.n
    v.drop(columns=["absolute_gap","gap"]).reset_index().to_csv(OUT/"conditional_reliability.csv",index=False)


def historical(path, model_dir):
    sys.path.insert(0,str(model_dir.resolve()))
    from observed_temporal_experiment import make_panel, gaussian_crps
    from observed_spatial_experiment import fit_ridge, transfer_features
    data = pd.read_csv(path,usecols=["station","date","tmin_c"],parse_dates=["date"])
    data = data.loc[data.date < "2013-01-01"].copy()
    folds, verification = [], []
    for h in [1,3,5]:
        p = make_panel(data,h)
        x, y, season = transfer_features(p), p.y.to_numpy(), seasons(p.target_date)
        for site in sorted(p.station.unique()):
            other = p.station.ne(site).to_numpy()
            train = other & p.split.eq("train").to_numpy()
            cal = other & (p.origin_date.dt.year==2011).to_numpy() & (p.target_date.dt.year==2011).to_numpy()
            test = ~other & (p.origin_date.dt.year==2012).to_numpy() & (p.target_date.dt.year==2012).to_numpy()
            if not test.any():
                continue
            prediction, _ = fit_ridge(x,y,train)
            err = y[cal]-prediction[cal]
            mu = prediction[test] + err.mean()
            base = max(err.std(ddof=1),.1)
            local = np.full(test.sum(),base)
            for s in SEASONS:
                mask = season[cal]==s
                fallback = mask.sum()<30
                scale = base if fallback else max(err[mask].std(ddof=1),.1)
                local[season[test]==s] = scale
                folds.append([h,site,s,train.sum(),cal.sum(),mask.sum(),test.sum(),base,scale,err.mean(),fallback])
            for rule, sigma in [("constant",np.full_like(mu,base)),("seasonal",local)]:
                verification.append(pd.DataFrame(dict(h=h,station=site,season=season[test],rule=rule,
                    coverage=np.abs(y[test]-mu)<=Z*sigma,width=2*Z*sigma,crps=gaussian_crps(y[test],mu,sigma))))
    pd.DataFrame(folds,columns=["h","heldout","season","n_train","n_cal","n_cal_season","n_test","global_sigma","season_sigma","bias_adjustment","fallback"]).to_csv(OUT/"historical_scale_folds.csv",index=False)
    v = pd.concat(verification)
    allseasons = pd.concat([v,v.assign(season="All")])
    for label,keys in [("pooled",["h","rule","season"]),("sites",["h","rule","season","station"])]:
        allseasons.groupby(keys).agg(n=("crps","size"),sites=("station","nunique"),coverage=("coverage","mean"),
            width=("width","mean"),crps=("crps","mean")).reset_index().to_csv(OUT/f"historical_scale_{label}.csv",index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ["historical","model_dir","forecast"]:
        parser.add_argument(key,type=Path)
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    historical(args.historical,args.model_dir)
    conditional(prepare(pd.read_csv(args.forecast,parse_dates=["origin_date","target_date"])))

