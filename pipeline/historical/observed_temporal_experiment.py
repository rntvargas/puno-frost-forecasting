"""Temporal SENAMHI-only baselines with held-out Gaussian calibration.

Forecast origin means immediately after the origin-date Tmin becomes available,
not a fixed UTC issuance. Horizons refer to daily observation-date increments.
Only Tmin values at/before the origin are used. GEFS is not used here.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def cdf(x):
    x = np.asarray(x, dtype=float)
    return np.fromiter((0.5 * (1 + math.erf(float(z) / math.sqrt(2))) for z in x), dtype=float, count=len(x))


def gaussian_crps(y, mu, sigma):
    z = (np.asarray(y) - np.asarray(mu)) / sigma
    return sigma * (z * (2 * cdf(z) - 1) + 2 * np.exp(-z*z/2) / math.sqrt(2*math.pi) - 1 / math.sqrt(math.pi))


def auc(y, prob):
    y = np.asarray(y, dtype=int)
    npos = int(y.sum())
    nneg = len(y) - npos
    if not npos or not nneg:
        return None
    order = np.argsort(prob, kind="stable")
    p, labels = np.asarray(prob)[order], y[order]
    starts = np.r_[0, np.flatnonzero(np.diff(p)) + 1]
    ends = np.r_[starts[1:], len(p)]
    ranksum = sum((a + 1 + b) / 2 * labels[a:b].sum() for a, b in zip(starts, ends))
    return float((ranksum - npos * (npos + 1) / 2) / (npos * nneg))


def date_split(series):
    return np.where(series < pd.Timestamp("2011-01-01"), "train", np.where(series < pd.Timestamp("2013-01-01"), "calibration", "test"))


def make_panel(data, horizon):
    pieces = []
    for station, group in data.groupby("station", sort=True):
        if group["date"].duplicated().any():
            raise ValueError(f"Duplicate station/date: {station}")
        g = group.set_index("date").sort_index().asfreq("D")
        piece = pd.DataFrame(index=g.index)
        for lag in range(14):
            piece[f"tmin_lag{lag}"] = g["tmin_c"].shift(lag)
        piece["y"] = g["tmin_c"].shift(-horizon)
        piece["station"] = station
        piece["origin_date"] = piece.index
        piece["target_date"] = piece.index + pd.Timedelta(days=horizon)
        piece["split"] = date_split(piece["origin_date"])
        # Purge origins whose future target crosses a fit/calibration boundary.
        piece = piece[(piece.index >= "2000-01-01") & (piece["split"] == date_split(piece["target_date"]))]
        piece = piece.dropna(subset=[f"tmin_lag{k}" for k in range(14)] + ["y"])
        piece["horizon_days"] = horizon
        pieces.append(piece.reset_index(drop=True))
    return pd.concat(pieces, ignore_index=True)


def features(panel, station_names):
    history = panel[[f"tmin_lag{k}" for k in range(14)]].to_numpy(float)
    phase = 2 * math.pi * (panel["target_date"].dt.dayofyear.to_numpy() - 1) / 365.25
    station = np.column_stack([(panel["station"] == s).to_numpy(float) for s in station_names])
    return np.column_stack([history, history.mean(axis=1), history.std(axis=1), np.sin(phase), np.cos(phase), station])


def ridge_predictions(panel, station_names, alpha=10.0):
    train = panel["split"].eq("train").to_numpy()
    x = features(panel, station_names)
    center, scale = x[train].mean(axis=0), x[train].std(axis=0)
    scale[scale < 1e-9] = 1
    x = np.column_stack([np.ones(len(x)), (x - center) / scale])
    penalty = np.eye(x.shape[1]) * alpha
    penalty[0, 0] = 0
    beta = np.linalg.solve(x[train].T @ x[train] + penalty, x[train].T @ panel.loc[train, "y"].to_numpy(float))
    return x @ beta


def climatology_predictions(panel, source):
    past = source[(source["date"] >= "2000-01-01") & (source["date"] <= "2010-12-31")].dropna(subset=["tmin_c"]).copy()
    past["month"] = past["date"].dt.month
    monthly = past.groupby(["station", "month"])["tmin_c"].mean().to_dict()
    return np.array([monthly[(s, m)] for s, m in zip(panel["station"], panel["target_date"].dt.month)])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--observed", default="data/processed/senamhi/senamhi_daily_puno_observed.csv")
    ap.add_argument("--out-dir", default="data/processed/observed_experiment_v1")
    ap.add_argument("--bootstrap", type=int, default=500)
    args = ap.parse_args()
    source = pd.read_csv(args.observed, parse_dates=["date"], dtype={"station_code": str})
    source["tmin_c"] = pd.to_numeric(source["tmin_c"], errors="coerce")
    finite = source["tmin_c"].dropna()
    if not finite.between(-40, 40).all():
        raise ValueError("Unexpected Tmin range; inspect QC/sentinels before fitting")
    station_names = sorted(source["station"].unique())
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    predictions, metrics, bootstraps, audit_horizons = [], [], [], []
    rng = np.random.default_rng(20261128)
    for horizon in (1, 3, 5):
        panel = make_panel(source, horizon)
        train = panel["split"].eq("train").to_numpy()
        calibration = panel["split"].eq("calibration").to_numpy()
        test = panel["split"].eq("test").to_numpy()
        if min(train.sum(), calibration.sum(), test.sum()) < 100:
            raise ValueError("Insufficient train, calibration or test rows")
        if not (panel.loc[train, "target_date"].max() < panel.loc[calibration, "origin_date"].min() and panel.loc[calibration, "target_date"].max() < panel.loc[test, "origin_date"].min()):
            raise ValueError("Fit or calibration labels occur after next-partition origins")
        raw = {
            "persistence": panel["tmin_lag0"].to_numpy(float),
            "station_month_climatology": climatology_predictions(panel, source),
            "ridge_history_calendar_station": ridge_predictions(panel, station_names),
        }
        scores = {}
        y = panel.loc[test, "y"].to_numpy(float)
        cal_models = {}
        for model, point in raw.items():
            # Continuous Gaussian uncertainty is estimated only on calibration years.
            residuals = panel.loc[calibration, "y"].to_numpy(float) - point[calibration]
            bias_adjustment = float(residuals.mean())
            sigma = max(float(residuals.std(ddof=1)), 0.1)
            # Keep raw point estimates for deterministic comparisons; calibrate mu for probabilities.
            mu = point[test] + bias_adjustment
            error = point[test] - y
            crps = gaussian_crps(y, mu, sigma)
            p0, pm2 = cdf((0 - mu) / sigma), cdf((-2 - mu) / sigma)
            b0, bm2 = (p0 - (y <= 0))**2, (pm2 - (y <= -2))**2
            scores[model] = {"crps": crps, "brier_0c": b0, "rmse_error_squared": error**2}
            cal_models[model] = {"bias_adjustment_c": bias_adjustment, "sigma_c": sigma}
            for period, mask in [("all_test", np.ones(len(y), dtype=bool)), ("test_2013", panel.loc[test, "target_date"].dt.year.to_numpy() == 2013)]:
                if not mask.any():
                    continue
                metrics.append({
                    "horizon_days": horizon, "model": model, "period": period, "n": int(mask.sum()),
                    "rmse_raw_point_c": float(np.sqrt(np.mean(error[mask]**2))),
                    "mae_raw_point_c": float(np.mean(np.abs(error[mask]))),
                    "bias_raw_point_c": float(np.mean(error[mask])),
                    "crps_gaussian_c": float(np.mean(crps[mask])),
                    "brier_0c": float(np.mean(b0[mask])), "brier_m2c": float(np.mean(bm2[mask])),
                    "roc_auc_0c": auc(y[mask] <= 0, p0[mask]),
                    "frost_rate_0c": float(np.mean(y[mask] <= 0)),
                })
            pred = panel.loc[test, ["station", "origin_date", "target_date", "horizon_days"]].copy()
            pred["model"], pred["observed_tmin_c"] = model, y
            pred["raw_point_c"], pred["calibrated_mean_c"], pred["sigma_c"] = point[test], mu, sigma
            pred["prob_frost_0c"], pred["prob_frost_m2c"] = p0, pm2
            predictions.append(pred)
        dates = panel.loc[test, "target_date"].to_numpy()
        for baseline in ("persistence", "station_month_climatology"):
            for metric in ("crps", "brier_0c"):
                diff = scores["ridge_history_calendar_station"][metric] - scores[baseline][metric]
                blocks = pd.DataFrame({"date": dates, "difference": diff}).groupby("date")["difference"].agg(["sum", "count"])
                blocks = blocks.reindex(pd.date_range(blocks.index.min(), blocks.index.max(), freq="D"), fill_value=0)
                sums, counts = blocks["sum"].to_numpy(), blocks["count"].to_numpy()
                estimates = []
                block_length = min(14, len(blocks))
                for _ in range(args.bootstrap):
                    starts = rng.integers(0, len(blocks) - block_length + 1, math.ceil(len(blocks) / block_length))
                    indices = (starts[:, None] + np.arange(block_length)).ravel()[:len(blocks)]
                    estimates.append(sums[indices].sum() / counts[indices].sum())
                bootstraps.append({"horizon_days": horizon, "baseline": baseline, "metric": metric, "difference_ridge_minus_baseline": float(diff.mean()), "ci_025": float(np.quantile(estimates, 0.025)), "ci_975": float(np.quantile(estimates, 0.975)), "resamples": args.bootstrap, "block": "14_consecutive_calendar_days_all_stations", "calendar_days": len(blocks)})
        audit_horizons.append({
            "horizon_days": horizon, "rows_by_split": panel["split"].value_counts().to_dict(),
            "test_stations": sorted(panel.loc[test, "station"].unique()),
            "test_origin_start": str(panel.loc[test, "origin_date"].min().date()),
            "test_target_end": str(panel.loc[test, "target_date"].max().date()),
            "label_availability_check": "passed", "calibration": cal_models,
        })
    pd.DataFrame(metrics).to_csv(out / "metrics.csv", index=False)
    pd.concat(predictions, ignore_index=True).to_csv(out / "test_predictions.csv", index=False)
    pd.DataFrame(bootstraps).to_csv(out / "paired_date_bootstrap.csv", index=False)
    with Path(args.observed).open("rb") as f:
        source_hash = hashlib.file_digest(f, "sha256").hexdigest()
    audit = {
        "experiment": "SENAMHI observed-history temporal baseline",
        "runtime": {"python": sys.version, "numpy": np.__version__, "pandas": pd.__version__},
        "experiment_code_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "source": str(args.observed), "source_sha256": source_hash,
        "origin": "after origin-date daily Tmin has become available; no fixed UTC issue time claimed",
        "horizons": "1,3,5 future daily observation dates; not exact UTC-hour lead times",
        "training": "origin and target in 2000-2010", "calibration": "origin and target in 2011-2012", "test": "origin and target from 2013 onward",
        "features": "14 consecutive daily Tmin readings at/before origin, history mean/std, known target calendar sine/cosine, station indicators",
        "ridge_alpha": 10.0, "alpha_selected_on_test": False,
        "missingness": "complete 14-day Tmin histories and observed target; calendar gaps preserved; no imputation",
        "models_share_test_rows": True, "gefs_used": False,
        "bootstrap_note": "Paired moving blocks of 14 consecutive calendar days preserve within-block temporal and same-date station dependence. Results are conditional on the available stations/years; block-length sensitivity remains pending.",
        "limitations": ["Temporal evaluation only; no spatial transfer or TFT-GNN claim.", "Late test coverage varies by station; report the common 2013 subset separately.", "Gaussian distributions use pooled bias/scale fitted on calibration years; Gaussian assumptions require reliability assessment.", "Observational-history benchmark does not resolve GEFS observation-window alignment."],
        "horizons_audit": audit_horizons,
    }
    (out / "audit.json").write_text(json.dumps(audit, indent=2, ensure_ascii=False), encoding="utf-8")
    print(pd.DataFrame(metrics).query("period == 'all_test'").to_string(index=False))
    print(json.dumps({"prediction_rows": sum(len(p) for p in predictions), "audit": str(out / 'audit.json')}, indent=2))


if __name__ == "__main__":
    main()
