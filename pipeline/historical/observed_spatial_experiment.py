"""Leave-one-station-out temporal transfer with recent local Tmin history.

The held-out station contributes no labels to fitting, scaling, climatology or
probability calibration. Its available 14-day history is an input at prediction.
This is transfer to an instrumented station, not forecasting an ungauged site.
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

from observed_temporal_experiment import auc, cdf, gaussian_crps, make_panel


def transfer_features(panel):
    history = panel[[f"tmin_lag{k}" for k in range(14)]].to_numpy(float)
    phase = 2 * math.pi * (panel.target_date.dt.dayofyear.to_numpy() - 1) / 365.25
    return np.column_stack([history, history.mean(axis=1), history.std(axis=1), np.sin(phase), np.cos(phase)])


def fit_ridge(x, y, mask, alpha=10.0):
    if mask.sum() < 2:
        raise ValueError("Insufficient fitting data")
    center, scale = x[mask].mean(axis=0), x[mask].std(axis=0)
    scale[scale < 1e-9] = 1
    design = np.column_stack([np.ones(len(x)), (x - center) / scale])
    penalty = np.eye(design.shape[1]) * alpha
    penalty[0, 0] = 0
    beta = np.linalg.solve(design[mask].T @ design[mask] + penalty, design[mask].T @ y[mask])
    return design @ beta, {"center": center.tolist(), "scale": scale.tolist(), "coefficients": beta.tolist()}


def fold_predictions(panel, heldout, alpha=10.0):
    other = panel.station.ne(heldout).to_numpy()
    train = panel.split.eq("train").to_numpy() & other
    calibration = panel.split.eq("calibration").to_numpy() & other
    if calibration.sum() < 2:
        raise ValueError("Insufficient other-station calibration data")
    y = panel.y.to_numpy(float)
    ridge, fitted = fit_ridge(transfer_features(panel), y, train, alpha)
    past = panel.loc[train, ["station", "target_date", "y"]].copy()
    past["month"] = past.target_date.dt.month
    # Equal station weights within each month prevent long records dominating.
    station_month = past.groupby(["station", "month"]).y.mean().reset_index()
    regional = station_month.groupby("month").y.mean().to_dict()
    fallback = float(station_month.groupby("station").y.mean().mean())
    climatology = np.array([regional.get(m, fallback) for m in panel.target_date.dt.month])
    points = {"persistence_LOSO": panel.tmin_lag0.to_numpy(float), "regional_climatology_LOSO": climatology, "ridge_LOSO": ridge}
    calibration_parameters = {}
    for name, prediction in points.items():
        residuals = y[calibration] - prediction[calibration]
        calibration_parameters[name] = {"bias_adjustment_c": float(residuals.mean()), "sigma_c": max(float(residuals.std(ddof=1)), 0.1)}
    fit_stations = sorted(panel.loc[train, "station"].unique())
    cal_stations = sorted(panel.loc[calibration, "station"].unique())
    if heldout in fit_stations or heldout in cal_stations:
        raise ValueError("Held-out station entered model fitting")
    return points, calibration_parameters, {
        "heldout_station": heldout, "fit_stations": fit_stations, "calibration_stations": cal_stations,
        "fit_rows": int(train.sum()), "calibration_rows": int(calibration.sum()),
        "fit_target_end": str(panel.loc[train, "target_date"].max().date()),
        "calibration_target_end": str(panel.loc[calibration, "target_date"].max().date()),
        "heldout_excluded_from_fit_and_calibration": True,
        "ridge_parameters": fitted, "regional_climatology": regional,
        "probability_calibration": calibration_parameters,
    }


def prediction_frame(panel, mask, model, raw, calibration, spatial=True):
    rows = panel.loc[mask, ["station", "origin_date", "target_date", "horizon_days", "y"]].copy()
    rows = rows.rename(columns={"y": "observed_tmin_c"})
    y = rows.observed_tmin_c.to_numpy(float)
    point = np.asarray(raw)[mask]
    mu, sigma = point + calibration["bias_adjustment_c"], calibration["sigma_c"]
    p0, pm2 = cdf(-mu / sigma), cdf((-2 - mu) / sigma)
    rows["model"], rows["spatial_holdout"] = model, int(spatial)
    rows["raw_point_c"], rows["calibrated_mean_c"], rows["sigma_c"] = point, mu, sigma
    rows["prob_frost_0c"], rows["prob_frost_m2c"] = p0, pm2
    rows["crps_c"] = gaussian_crps(y, mu, sigma)
    rows["brier_0c"] = (p0 - (y <= 0))**2
    rows["squared_error_c2"] = (point - y)**2
    return rows


def summarize(rows):
    y = rows.observed_tmin_c.to_numpy(float)
    error = rows.raw_point_c.to_numpy(float) - y
    return {"n": len(rows), "rmse_raw_point_c": float(np.sqrt(np.mean(error**2))),
            "mae_raw_point_c": float(np.mean(abs(error))), "bias_raw_point_c": float(error.mean()),
            "crps_gaussian_c": float(rows.crps_c.mean()), "brier_0c": float(rows.brier_0c.mean()),
            "brier_m2c": float(np.mean((rows.prob_frost_m2c.to_numpy() - (y <= -2))**2)),
            "roc_auc_0c": auc(y <= 0, rows.prob_frost_0c.to_numpy()),
            "coverage_90": float(np.mean(abs(rows.calibrated_mean_c.to_numpy() - y) <= 1.6448536269514722 * rows.sigma_c.to_numpy()))}


def paired_bootstrap(data, resamples=500):
    rng = np.random.default_rng(20261129)
    results = []
    for horizon, group in data.groupby("horizon_days", sort=True):
        keys = ["station", "origin_date", "target_date"]
        ridge = group[group.model == "ridge_LOSO"].set_index(keys).sort_index()
        for baseline in ("persistence_LOSO", "regional_climatology_LOSO"):
            other = group[group.model == baseline].set_index(keys).sort_index()
            if not ridge.index.equals(other.index):
                raise ValueError("Unpaired model forecasts")
            for metric in ("crps_c", "brier_0c"):
                difference = ridge[metric] - other[metric]
                blocks = difference.groupby(level="target_date").agg(["sum", "count"])
                blocks = blocks.reindex(pd.date_range(blocks.index.min(), blocks.index.max(), freq="D"), fill_value=0)
                sums, counts = blocks["sum"].to_numpy(), blocks["count"].to_numpy()
                estimates = []
                length = min(14, len(blocks))
                for _ in range(resamples):
                    starts = rng.integers(0, len(blocks) - length + 1, math.ceil(len(blocks)/length))
                    positions = (starts[:, None] + np.arange(length)).ravel()[:len(blocks)]
                    estimates.append(sums[positions].sum() / counts[positions].sum())
                results.append({"horizon_days": int(horizon), "baseline": baseline, "metric": metric,
                                "difference_ridge_minus_baseline": float(difference.mean()),
                                "ci_025": float(np.quantile(estimates, .025)), "ci_975": float(np.quantile(estimates, .975)),
                                "resamples": resamples, "block_calendar_days": length})
    return pd.DataFrame(results)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--observed", default="data/processed/senamhi/senamhi_daily_puno_observed.csv")
    ap.add_argument("--out-dir", default="data/processed/observed_spatial_v1")
    ap.add_argument("--bootstrap", type=int, default=500)
    args = ap.parse_args()
    source = pd.read_csv(args.observed, parse_dates=["date"], dtype={"station_code": str})
    source.tmin_c = pd.to_numeric(source.tmin_c, errors="coerce")
    if not source.tmin_c.dropna().between(-40,40).all():
        raise ValueError("Unexpected Tmin range")
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    predictions, folds, skipped = [], [], []
    for horizon in (1,3,5):
        panel = make_panel(source, horizon)
        x = transfer_features(panel)
        y = panel.y.to_numpy(float)
        train = panel.split.eq("train").to_numpy()
        cal = panel.split.eq("calibration").to_numpy()
        temporal, _ = fit_ridge(x, y, train)
        residuals = y[cal] - temporal[cal]
        reference_cal = {"bias_adjustment_c": float(residuals.mean()), "sigma_c": max(float(residuals.std(ddof=1)), .1)}
        for station in sorted(source.station.unique()):
            mask = (panel.split.eq("test") & panel.station.eq(station)).to_numpy()
            if not mask.any():
                skipped.append({"station": station, "horizon_days": horizon, "reason": "no_complete_history_test_targets_from_2013"})
                continue
            points, calibration, audit = fold_predictions(panel, station)
            if min(audit["fit_rows"], audit["calibration_rows"]) < 100:
                raise ValueError("Insufficient fold data")
            first_origin = panel.loc[mask, "origin_date"].min()
            if pd.Timestamp(audit["calibration_target_end"]) >= first_origin:
                raise ValueError("Calibration labels cross into test origins")
            if pd.Timestamp(audit["fit_target_end"]) >= panel.loc[(panel.split == "calibration") & (panel.station != station), "origin_date"].min():
                raise ValueError("Training labels cross into calibration origins")
            audit.update({"horizon_days": horizon, "test_rows": int(mask.sum()), "test_origin_start": str(first_origin.date()),
                          "test_target_end": str(panel.loc[mask, "target_date"].max().date()), "time_availability_check": "passed"})
            folds.append(audit)
            for model, point in points.items():
                predictions.append(prediction_frame(panel, mask, model, point, calibration[model]))
            predictions.append(prediction_frame(panel, mask, "ridge_temporal_reference", temporal, reference_cal, spatial=False))
        print(f"Completed horizon {horizon}: {sum(f['horizon_days'] == horizon for f in folds)} held-out stations", flush=True)
    data = pd.concat(predictions, ignore_index=True)
    if data.duplicated(["station", "origin_date", "target_date", "horizon_days", "model"]).any():
        raise ValueError("Duplicate forecast key")
    for horizon, group in data.groupby("horizon_days"):
        key_sets = [frozenset(zip(rows.station, rows.origin_date, rows.target_date)) for _, rows in group.groupby("model")]
        if len(key_sets) != 4 or len(set(key_sets)) != 1:
            raise ValueError(f"Unpaired test cases at horizon {horizon}")
    metrics, station_metrics = [], []
    for (horizon, model), rows in data.groupby(["horizon_days", "model"], sort=True):
        for period, subset in [("all_test", rows), ("test_2013", rows[rows.target_date.dt.year == 2013])]:
            metrics.append({"horizon_days": horizon, "model": model, "period": period, **summarize(subset)})
        for station, group in rows.groupby("station", sort=True):
            station_metrics.append({"horizon_days": horizon, "model": model, "station": station, **summarize(group)})
    metrics = pd.DataFrame(metrics)
    station_metrics = pd.DataFrame(station_metrics)
    macro = station_metrics.groupby(["horizon_days", "model"])[["rmse_raw_point_c", "crps_gaussian_c", "brier_0c"]].mean().reset_index()
    macro = macro.rename(columns={k: "macro_station_mean_"+k for k in ("rmse_raw_point_c", "crps_gaussian_c", "brier_0c")})
    macro["n_stations"] = station_metrics.groupby(["horizon_days", "model"]).size().to_numpy()
    metrics.to_csv(out/"metrics.csv", index=False)
    station_metrics.to_csv(out/"station_metrics.csv", index=False)
    macro.to_csv(out/"macro_station_metrics.csv", index=False)
    data.to_csv(out/"test_predictions.csv", index=False)
    paired_bootstrap(data, args.bootstrap).to_csv(out/"paired_block_bootstrap.csv", index=False)
    with Path(args.observed).open("rb") as handle:
        source_hash = hashlib.file_digest(handle, "sha256").hexdigest()
    audit = {"experiment": "leave-one-station-out observed-history transfer", "source_sha256": source_hash,
             "runtime": {"python": sys.version, "numpy": np.__version__, "pandas": pd.__version__},
             "experiment_code_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
             "origin": "after origin-date Tmin is available; daily-date horizons 1,3,5; no fixed UTC origin",
             "training": "other stations, 2000-2010", "calibration": "other stations, 2011-2012", "test": "held-out station from 2013 onward",
             "features": "14 local Tmin lags, history mean/std, target-calendar sine/cosine; no station dummy or unverified static metadata",
             "ridge_alpha": 10.0, "ridge_temporal_reference": "same features and alpha; includes held-out station in pre-2013 fit/calibration; not a spatial holdout result",
             "local_history_at_heldout_station_allowed": True, "heldout_labels_used_in_spatial_models_fitting": False,
             "fold_count": len(folds), "test_stations": sorted(data.station.unique()), "skipped_station_horizons": skipped,
             "models_share_test_keys": True, "folds": folds,
             "limitations": ["Requires recent local observations at the transferred station.", "Internal validation across nine test-eligible stations; no geographic buffer or independent external station network.", "Model scales/climatology/calibration exclude held-out station, but stations may share regional weather dependence.", "Fourteen-day paired block confidence intervals condition on the available stations and do not quantify all spatial sampling uncertainty.", "This exploratory extension was designed after temporal baseline results were inspected; no test-based hyperparameter tuning was performed.", "GEFS, TFT and TFT-GNN are not evaluated here."],
             "method_reference": "https://doi.org/10.1111/ecog.02881"}
    (out/"audit.json").write_text(json.dumps(audit, indent=2, ensure_ascii=False), encoding="utf-8")
    print(metrics[metrics.period == "all_test"].to_string(index=False))
    print(json.dumps({"folds": len(folds), "prediction_rows": len(data), "outputs": str(out)}, indent=2))


if __name__ == "__main__":
    main()
