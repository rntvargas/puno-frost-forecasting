"""Apply the v6 model specification without recent fitting or recalibration."""
import os
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE/"modelos"))
from compare_frost_gam import KEYS, block_intervals, run_horizon
from observed_spatial_experiment import fold_predictions, prediction_frame, summarize
from observed_temporal_experiment import make_panel

OUT = HERE/"resultados"
NAMES = {"regional_climatology_LOSO":"climatology","persistence_LOSO":"persistence","ridge_LOSO":"ridge"}


def score_group(group):
    result = summarize(group)
    outcome = group.observed_tmin_c.le(0)
    call = group.prob_frost_0c.ge(.5)
    return {**result,"frost":int(outcome.sum()),"misses":int((outcome & ~call).sum()),
            "false_alarms":int((~outcome & call).sum()),"stations":group.station.nunique()}


def run():
    source = pd.read_csv(OUT/"temperaturas_diarias.csv",usecols=["station","date","tmin_c"],parse_dates=["date"])
    old = pd.read_csv(HERE/"predicciones_v6.csv.gz",parse_dates=["target_date","origin_date"])
    rscript = os.getenv("RSCRIPT") or shutil.which("Rscript")
    if not rscript:
        rscript = str(next(Path("C:/Program Files/R").glob("*/bin/Rscript.exe")))
    series, intervals, metrics, audit, issuance = [], [], [], [], []
    rng = np.random.default_rng(89412)
    with tempfile.TemporaryDirectory(dir=OUT) as scratch:
        for h in (1,3,5):
            panel = make_panel(source,h)
            gam,folds = run_horizon(source,h,rscript,Path(scratch))
            forecasts = [gam[gam.protocol.eq("held_out")].copy()]
            assert (pd.to_datetime(folds.calibration_target_end) <= "2012-12-31").all()
            assert (pd.to_datetime(folds.fit_target_end) <= "2010-12-31").all()
            for site in sorted(source.station.unique()):
                mask = (panel.split.eq("test") & panel.station.eq(site)).to_numpy()
                points,parameters,fold = fold_predictions(panel,site)
                assert site not in fold["fit_stations"] and site not in fold["calibration_stations"]
                assert fold["fit_target_end"] < "2011-01-01" and fold["calibration_target_end"] < "2013-01-01"
                for model,label in NAMES.items():
                    forecasts.append(prediction_frame(panel,mask,label,points[model],parameters[model]))
                audit.append((site,h,fold["fit_rows"],fold["calibration_rows"],fold["fit_target_end"],fold["calibration_target_end"]))
            all_rows = pd.concat(forecasts,ignore_index=True)
            baseline = old[(old.protocol=="held_out") & (old.horizon_days==h)].set_index(KEYS+["model"]).sort_index()
            replay = all_rows[(all_rows.target_date < "2016-01-01") & all_rows.model.isin(["ridge","gam"])].set_index(KEYS+["model"]).sort_index()
            assert baseline.index.equals(replay.index)
            for field in ["raw_point_c","calibrated_mean_c","sigma_c","observed_tmin_c","prob_frost_0c"]:
                np.testing.assert_allclose(replay[field],baseline[field],rtol=1e-7,atol=1e-7)
            recent = all_rows[all_rows.target_date >= "2016-01-01"].copy()
            assert recent.groupby(KEYS).size().eq(4).all() and not recent.duplicated(KEYS+["model"]).any()
            assert not recent.empty and recent.groupby(KEYS).observed_tmin_c.nunique().eq(1).all()
            recent.drop(columns=["protocol","spatial_holdout"],errors="ignore",inplace=True)
            series.append(recent)
            parts = {"all":recent,"through_2025":recent[recent.target_date < "2026-01-01"],
                     "2026_partial":recent[recent.target_date >= "2026-01-01"],
                     "austral_winter_JJA":recent[recent.target_date.dt.month.isin([6,7,8])]}
            for window,subset in parts.items():
                if subset.empty:
                    continue
                for model,g in subset.groupby("model"):
                    metrics.append({"horizon_days":h,"window":window,"model":model,**score_group(g)})
            a,b = (recent[recent.model==m].set_index(KEYS).sort_index() for m in ("gam","ridge"))
            assert a.index.equals(b.index)
            for row in block_intervals(a,b,rng):
                intervals.append(dict(horizon_days=h,**row))
            # Coverage uses every planned station/target day across the recent calendar,
            # including missing station months, independently of whether a target exists.
            days = pd.date_range("2017-01-01","2026-11-29")
            for site,data in source.groupby("station"):
                obs = data.set_index("date").tmin_c.asfreq("D")
                origin_ready = obs.rolling(14,min_periods=14).count().eq(14)
                can_issue = origin_ready.reindex(days-pd.Timedelta(days=h),fill_value=False).to_numpy()
                has_target = obs.reindex(days).notna().to_numpy()
                scored = recent[(recent.station == site) & (recent.model == "gam")]
                assert np.count_nonzero(can_issue & has_target) == len(scored)
                issuance.append((site,h,len(days),int(can_issue.sum()),len(scored)))
            print("Reproduced historical GAM/ridge on all matching forecasts and evaluated recent dates at horizon",h,flush=True)
    pd.concat(series,ignore_index=True).to_csv(OUT/"pronosticos_recientes.csv.gz",index=False)
    pd.DataFrame(metrics).to_csv(OUT/"metricas_recientes.csv",index=False)
    pd.DataFrame(intervals).to_csv(OUT/"comparacion_pareada.csv",index=False)
    pd.DataFrame(audit,columns=["station","horizon_days","n_fit","n_cal","last_fit_target","last_cal_target"]).to_csv(OUT/"auditoria_modelos.csv",index=False)
    pd.DataFrame(issuance,columns=["station","horizon_days","calendar_days","history_available","verified"]).to_csv(OUT/"disponibilidad_pronostico.csv",index=False)


if __name__ == "__main__":
    run()
