"""Paired comparison of a fixed additive model and historical ridge forecasts."""

from pathlib import Path
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

from observed_temporal_experiment import make_panel, gaussian_crps, cdf
from observed_spatial_experiment import transfer_features, summarize

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data" / "processed"
OUT = DATA / "observed_gam_v1"
SOURCE = DATA / "senamhi" / "senamhi_daily_puno_observed.csv"
KEYS = ["station", "horizon_days", "origin_date", "target_date"]
SCORES = ["squared_error_c2", "crps_c", "brier_0c"]


def score(table):
    y = table.observed_tmin_c
    mu, sigma = table.calibrated_mean_c, table.sigma_c
    table["prob_frost_0c"] = cdf(-mu / sigma)
    table["prob_frost_m2c"] = cdf((-2-mu) / sigma)
    table["crps_c"] = gaussian_crps(y, mu, sigma)
    table["brier_0c"] = (table.prob_frost_0c-y.le(0))**2
    table["squared_error_c2"] = (table.raw_point_c-y)**2
    return table


def block_intervals(a, b, rng):
    cols = [f"{model}_{metric}" for model in ("gam","ridge") for metric in SCORES]
    d = pd.DataFrame(np.column_stack([a[SCORES], b[SCORES]]), columns=cols)
    d["date"] = a.index.get_level_values("target_date")
    d["n"] = 1
    by_date = d.groupby("date").sum()
    days = pd.date_range(by_date.index.min(),by_date.index.max())
    arr = by_date.reindex(days,fill_value=0).to_numpy()
    def differences(total):
        values = total[...,:6] / total[...,6,None]
        values[..., [0,3]] = np.sqrt(values[..., [0,3]])
        return values[...,:3] - values[...,3:]
    estimate = differences(arr.sum(axis=0))
    cum = np.vstack([np.zeros(arr.shape[1]), arr.cumsum(axis=0)])
    for block in (7,14,28):
        length = np.full(int(np.ceil(len(days)/block)),block)
        length[-1] = len(days)-block*(len(length)-1)
        start = rng.integers(0,len(days)-block+1,size=(1000,len(length)))
        replicas = differences((cum[start+length]-cum[start]).sum(axis=1))
        for j,metric in enumerate(("rmse_c","crps_c","brier_0c")):
            low, high = np.quantile(replicas[:,j],[.025,.975])
            yield dict(metric=metric,block_days=block,estimate=estimate[j],ci025=low,ci975=high)


def run_horizon(source, h, rscript, scratch):
    p=make_panel(source,h)
    p["row_id"]=np.arange(len(p))
    for col,values in zip(["history_mean","history_sd","season_sin","season_cos"],transfer_features(p)[:,14:].T):
        p[col]=values
    panel_file=scratch/"panel.csv"
    result_file=scratch/"gam.csv"
    audit_file=scratch/"audit.csv"
    p.to_csv(panel_file,index=False)
    subprocess.run([rscript,"--vanilla",str(ROOT/"fit_frost_gam.R"),str(panel_file),str(result_file),str(audit_file)],check=True)
    forecasts=pd.read_csv(result_file)
    d=forecasts.merge(p[["row_id","split","y"]+KEYS],on="row_id",validate="many_to_one")
    assert len(forecasts)==len(d) and d.split.eq("test").all()
    d["protocol"]=np.where(d.fold=="ALL","known","held_out")
    assert d.loc[d.fold!="ALL","fold"].equals(d.loc[d.fold!="ALL","station"])
    d["calibrated_mean_c"]=d.raw_point_c+d.adjustment
    d["model"]="gam"
    out=score(d.rename(columns={"y":"observed_tmin_c"}).drop(columns=["split","row_id","adjustment","fold"]))
    return out,pd.read_csv(audit_file).assign(horizon_days=h)


def read_reference(folder, model, protocol):
    d=pd.read_csv(DATA/folder/"test_predictions.csv",parse_dates=["origin_date","target_date"])
    d=d[d.model==model].copy()
    d["model"],d["protocol"]="ridge",protocol
    return score(d)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    rscript=os.environ.get("RSCRIPT") or shutil.which("Rscript")
    if not rscript:
        rscript=str(next(Path("C:/Program Files/R").glob("*/bin/Rscript.exe")))
    OUT.mkdir(exist_ok=True,parents=True)
    observed=pd.read_csv(SOURCE,parse_dates=["date"])
    obs=observed.tmin_c.dropna()
    assert len(obs) and obs.between(-40,40).all()
    runs,folds=[],[]
    with tempfile.TemporaryDirectory(dir=OUT) as scratch:
        for h in (1,3,5):
            run,audit=run_horizon(observed,h,rscript,Path(scratch))
            runs.append(run)
            folds.append(audit)
            print(f"Completed GAM fits for horizon {h}",flush=True)
    gam=pd.concat(runs,ignore_index=True)
    ref=pd.concat([read_reference("observed_experiment_v1","ridge_history_calendar_station","known"),
                   read_reference("observed_spatial_v1","ridge_LOSO","held_out")],ignore_index=True)
    data=pd.concat([gam,ref[gam.columns]],ignore_index=True)
    intervals,scores,local=[],[],[]
    rng=np.random.default_rng(89412)
    for (protocol,h),rows in data.groupby(["protocol","horizon_days"]):
        a,b=(rows.loc[rows.model==m].set_index(KEYS).sort_index() for m in ("gam","ridge"))
        assert a.index.is_unique and a.index.equals(b.index)
        np.testing.assert_array_equal(a.observed_tmin_c,b.observed_tmin_c)
        for ci in block_intervals(a,b,rng):
            intervals.append(dict(protocol=protocol,horizon_days=h,**ci))
        for model, group in rows.groupby("model"):
            for period,sub in [("full",group),("2013",group[group.target_date.dt.year==2013])]:
                scores.append(dict(protocol=protocol,horizon_days=h,model=model,period=period,**summarize(sub)))
            for site,sub in group.groupby("station"):
                local.append(dict(protocol=protocol,horizon_days=h,station=site,model=model,**summarize(sub)))
    data.to_csv(OUT/"predictions.csv.gz",index=False)
    pd.DataFrame(scores).to_csv(OUT/"metrics.csv",index=False)
    pd.DataFrame(local).to_csv(OUT/"stations.csv",index=False)
    pd.DataFrame(intervals).to_csv(OUT/"paired.csv",index=False)
    pd.concat(folds).to_csv(OUT/"folds.csv",index=False)
    files=[SOURCE,ROOT/"fit_frost_gam.R",Path(__file__),ROOT/"observed_temporal_experiment.py",ROOT/"observed_spatial_experiment.py",
           DATA/"observed_experiment_v1"/"test_predictions.csv",DATA/"observed_spatial_v1"/"test_predictions.csv"]
    meta=dict(input_sha256={str(f.relative_to(ROOT)):sha(f) for f in files},python=sys.version,
              numpy=np.__version__,pandas=pd.__version__,paired_keys=KEYS,bootstrap_draws=1000,bootstrap_seed=89412,
              comparison="Exploratory. Specification fixed before scoring the GAM, after ridge test results had been viewed.")
    (OUT/"audit.json").write_text(json.dumps(meta,indent=2),encoding="utf-8")


if __name__=="__main__":
    main()
