"""Join SENAMHI archives by official legacy ID, preserving missing days and flags."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from descargar import CUTOFF, HERE, RAW, BASE

OUT = HERE / "resultados"
START = pd.Timestamp("2016-01-01")
END = pd.Timestamp(CUTOFF)
IDS = {"station_code": str, "station_id": str}
COLS = ["station","station_code","station_id","date","source","tmin_reported_c",
        "tmax_reported_c","tmin_c","tmin_qc"]


def assemble():
    OUT.mkdir(exist_ok=True)
    catalogue = pd.DataFrame(json.loads((RAW / "catalogo.json").read_bytes())["data"])
    selection = pd.read_csv(HERE / "seleccion.csv", dtype=IDS)[["station","station_code"]]
    candidates = catalogue[(catalogue.subTypeId == "C") & (catalogue.departmentId == "21")]
    selected = selection.merge(candidates, left_on="station_code",right_on="legacyStationId",validate="one_to_one")
    assert len(selected) == len(selection) == 11
    coverage = []
    rows = []
    manifest = pd.read_csv(HERE/"manifiesto.csv",dtype=str).set_index(["station_id","year_month"])
    assert manifest.index.is_unique
    for s in selected.itertuples():
        folder = RAW / s.stationId
        months = [p["id"] for p in json.loads((folder/"periodos.json").read_bytes())["data"]
                  if START.strftime("%Y%m") <= p["id"] <= END.strftime("%Y%m")]
        assert len(set(months)) == len(months)
        for month in sorted(months):
            data = (folder/(month+".json")).read_bytes()
            provenance = manifest.loc[(s.stationId,month)]
            assert hashlib.sha256(data).hexdigest() == provenance.sha256
            assert provenance.url == f"{BASE}/{s.stationId}/readings?period={month}"
            payload = json.loads(data)["data"]
            units = {c["column"]:c["unit"] for c in payload["columns"]}
            assert units.get("TEMPERATURA_MINIMA") == "°C" and units.get("TEMPERATURA_MAXIMA") == "°C"
            for record in payload["readings"]:
                day = pd.Timestamp(record["date"])
                if day > END:
                    continue
                assert day.strftime("%Y%m") == month and not record["time"]
                values = {v["column"]:v["value"] for v in record["values"]}
                assert len(values) == len(record["values"])
                rows.append((s.station,s.station_code,s.stationId,day,values.get("TEMPERATURA_MINIMA"),
                             values.get("TEMPERATURA_MAXIMA")))
        coverage.append((s.station,s.station_code,s.stationId,s.name,s.latitude,s.longitude,s.altitude,
                         min(months),max(months),len(months)))
    assert sum(s[-1] for s in coverage) == len(manifest)
    crosswalk = pd.DataFrame(coverage,columns=["station","station_code","station_id","official_name","latitude",
                             "longitude","elevation_m","first_month","last_month","published_months"])
    crosswalk.to_csv(OUT/"estaciones.csv",index=False)
    recent = pd.DataFrame(rows,columns=["station","station_code","station_id","date","tmin_reported_c","tmax_reported_c"])
    assert not recent.duplicated(["station_code","date"]).any()
    tn = pd.to_numeric(recent.tmin_reported_c,errors="raise")
    tx = pd.to_numeric(recent.tmax_reported_c,errors="raise")
    # A missing or implausible maximum cannot invalidate an otherwise usable minimum.
    recent["tmin_qc"] = np.select([tn.isna(), ~tn.between(-40,40), tx.between(-40,50) & tn.gt(tx)],
                                 ["missing","outside_range","min_gt_max"], default="accepted")
    recent["tmin_c"] = tn.where(recent.tmin_qc.eq("accepted"))
    recent["source"] = "SENAMHI_observatorio"
    recent[COLS].sort_values(["station_code","date"]).to_csv(OUT/"observaciones_recientes.csv",index=False)
    hist = pd.read_csv(HERE/"historico_v6.csv",dtype=IDS,parse_dates=["date"])
    assert hist.date.max() < START and recent.date.min() >= START
    hist = hist.merge(crosswalk[["station_code","station_id"]],on="station_code",validate="many_to_one")
    hist["source"] = "SENAMHI_archivo_QC"
    hist["tmin_reported_c"],hist["tmax_reported_c"] = hist.tmin_c,hist.tmax_c
    hist["tmin_qc"] = np.where(hist.tmin_c.isna(),"missing","accepted")
    combined = pd.concat([hist[COLS],recent[COLS]],ignore_index=True).sort_values(["station_code","date"])
    assert len(combined) == len(hist)+len(recent) and not combined.duplicated(["station_code","date"]).any()
    combined.to_csv(OUT/"temperaturas_diarias.csv",index=False)
    calendar = pd.MultiIndex.from_product([crosswalk.station, pd.date_range(START,END)],names=["station","date"])
    frame = recent.set_index(["station","date"]).reindex(calendar).reset_index()
    frame["year"] = frame.date.dt.year
    frame["published_row"] = frame.source.notna()
    frame["accepted"] = frame.tmin_c.notna()
    frame["frost"] = frame.tmin_c.le(0)
    annual = frame.groupby(["station","year"]).agg(calendar_days=("date","size"),published_rows=("published_row","sum"),
             usable_tmin=("accepted","sum"),frost_days=("frost","sum")).reset_index()
    annual["coverage_pct"] = 100*annual.usable_tmin/annual.calendar_days
    annual.to_csv(OUT/"cobertura_anual.csv",index=False)
    frame["month"] = frame.date.dt.strftime("%Y%m")
    monthly = frame.groupby(["station","month"]).agg(calendar_days=("date","size"),
                 published_rows=("published_row","sum"),usable_tmin=("accepted","sum")).reset_index()
    monthly = monthly.merge(crosswalk[["station","station_id","station_code"]],on="station",validate="many_to_one")
    monthly["month_listed"] = [(code,month) in manifest.index for code,month in zip(monthly.station_id,monthly.month)]
    monthly["calendar_days_without_tmin"] = monthly.calendar_days - monthly.usable_tmin
    assert monthly.month_listed.sum() == len(manifest) and not monthly.loc[~monthly.month_listed,"published_rows"].any()
    monthly.to_csv(OUT/"cobertura_mensual.csv",index=False)
    print(recent.tmin_qc.value_counts().to_string(),flush=True)
    print(recent.groupby("station").tmin_c.agg(["min","max","count"]).to_string(),flush=True)


if __name__ == "__main__":
    assemble()
