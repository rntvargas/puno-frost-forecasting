from __future__ import annotations

import csv
import glob
import json
import re
from collections import defaultdict
from datetime import datetime
from pathlib import Path


def hour_from_provider(value: str) -> int:
    # Provider encodes 00:00 as 00000, 01:00 as 10000, ..., 23:00 as 230000.
    return int(value) // 10000


PUNO_QC_STATIONS = {
    "000708": "Puno",
    "000776": "Ayaviri",
    "000779": "Lampa",
    "000781": "Azangaro",
    "000803": "Crucero_Alto",
    "000827": "Cojata",
    "000878": "Mazocruz",
    "000880": "Juli",
    "000882": "Yunguyo",
    "000883": "Desaguadero",
    "007415": "Crucero",
}


def numeric_qc(value: str):
    value = value.strip()
    if value in ("", "S/D", "NaN", "nan", "-99.9", "-99.90", "-999"):
        return None
    return float(value)


def load_puno_qc(station_csv: str = "stations.csv"):
    """Read SENAMHI's authenticated daily QC TXT downloads for Puno."""
    metadata = {}
    with open(station_csv, encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            metadata[row["station"]] = {
                "station": row["station"],
                "latitude": row["latitude"],
                "longitude": row["longitude"],
                "elevation_m": row["elevation_m"],
                "department": "PUNO",
                "source": row["source"],
            }

    daily = []
    audit = {"files": {}, "station_count": 0, "rows": 0}
    for path in sorted(glob.glob("data/raw/senamhi/qc*.txt")):
        match = re.search(r"qc(\d{8})", Path(path).name)
        if not match:
            continue
        # Downloads pad the numeric station code to eight digits (e.g. qc00000708),
        # while the SENAMHI route uses six digits (000708).
        code = f"{int(match.group(1)):06d}"
        if code not in PUNO_QC_STATIONS:
            continue
        station = PUNO_QC_STATIONS[code]
        base = metadata.get(station, {"station": station, "department": "PUNO"})
        counts = {"rows": 0, "missing_tmin": 0, "missing_tmax": 0, "missing_pp": 0, "frost_0c_rows": 0, "frost_m2c_rows": 0}
        min_date = None
        max_date = None
        with open(path, encoding="utf-8-sig", newline="") as handle:
            for raw in handle:
                parts = raw.strip().split()
                if len(parts) < 6:
                    continue
                year, month, day = map(int, parts[:3])
                # SENAMHI's historical TXT order is: date, precipitation,
                # maximum temperature, minimum temperature.
                pp = numeric_qc(parts[3])
                tmax = numeric_qc(parts[4])
                tmin = numeric_qc(parts[5])
                date = datetime(year, month, day).date().isoformat()
                min_date = date if min_date is None else min(min_date, date)
                max_date = date if max_date is None else max(max_date, date)
                counts["rows"] += 1
                counts["missing_tmin"] += int(tmin is None)
                counts["missing_tmax"] += int(tmax is None)
                counts["missing_pp"] += int(pp is None)
                if tmin is not None:
                    counts["frost_0c_rows"] += int(tmin <= 0.0)
                    counts["frost_m2c_rows"] += int(tmin <= -2.0)
                daily.append({
                    **base,
                    "station_code": code,
                    "date": date,
                    "tmin_c": "" if tmin is None else tmin,
                    "tmax_c": "" if tmax is None else tmax,
                    "pp_sum_mm": "" if pp is None else pp,
                    "frost_0c": "" if tmin is None else int(tmin <= 0.0),
                    "frost_m2c": "" if tmin is None else int(tmin <= -2.0),
                })
        counts.update({"min_date": min_date, "max_date": max_date, "file": Path(path).name, "station": station, "station_code": code})
        audit["files"][code] = counts

    audit["station_count"] = len(audit["files"])
    audit["rows"] = sum(item["rows"] for item in audit["files"].values())
    return daily, metadata, audit


def write_puno_qc_outputs() -> None:
    daily, metadata, audit = load_puno_qc()
    out_dir = Path("data/processed/senamhi")
    out_dir.mkdir(parents=True, exist_ok=True)
    out_csv = out_dir / "senamhi_daily_puno_observed.csv"
    fields = ["station", "station_code", "latitude", "longitude", "elevation_m", "department", "source", "date", "tmin_c", "tmax_c", "pp_sum_mm", "frost_0c", "frost_m2c"]
    with out_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(daily)
    meta_csv = out_dir / "senamhi_puno_station_metadata.csv"
    meta_fields = ["station", "station_code", "latitude", "longitude", "elevation_m", "department", "source"]
    with meta_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=meta_fields)
        writer.writeheader()
        for code, station in PUNO_QC_STATIONS.items():
            if station in metadata:
                writer.writerow({**metadata[station], "station_code": code})
    (out_dir / "senamhi_puno_qc_audit.json").write_text(json.dumps(audit, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"Wrote {len(daily)} daily Puno observations to {out_csv}")
    print(json.dumps(audit, indent=2, ensure_ascii=False))


def main() -> None:
    if glob.glob("data/raw/senamhi/qc*.txt"):
        write_puno_qc_outputs()
        return
    paths = glob.glob("data/raw/senamhi/*.csv")
    if not paths:
        raise SystemExit("No SENAMHI CSV found")
    source = paths[0]
    grouped = defaultdict(list)
    metadata = {}
    with open(source, encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            station = row["ESTACION"]
            hour = hour_from_provider(row["HORA"])
            timestamp = datetime.strptime(row["FECHA"] + f"{hour:02d}", "%Y%m%d%H")
            metadata[station] = {
                "station": station,
                "latitude": row["LATITUD"],
                "longitude": row["LONGITUD"],
                "elevation_m": row["ALTITUD"],
                "department": row["DEPARTAMENTO"],
                "province": row["PROVINCIA"],
                "district": row["DISTRITO"],
                "network": row["RED"],
            }
            def numeric(field):
                value = row[field].strip()
                if value in ("", "S/D", "NaN", "nan"):
                    return None
                return float(value)
            grouped[(station, timestamp.date().isoformat())].append({
                "timestamp": timestamp,
                "temp": numeric("TEMP"),
                "rh": numeric("HR"),
                "pp": numeric("PP"),
            })

    daily = []
    for (station, day), values in sorted(grouped.items()):
        temps = [x["temp"] for x in values if x["temp"] is not None]
        rhs = [x["rh"] for x in values if x["rh"] is not None]
        pps = [x["pp"] for x in values if x["pp"] is not None]
        if not temps:
            continue
        base = metadata[station]
        daily.append({
            **base,
            "date": day,
            "n_temp_obs": len(temps),
            "n_rh_obs": len(rhs),
            "n_pp_obs": len(pps),
            "tmin_c": min(temps),
            "tmax_c": max(temps),
            "tmean_c": sum(temps) / len(temps),
            "rh_mean_pct": sum(rhs) / len(rhs) if rhs else "",
            "pp_sum_mm": sum(pps) if pps else "",
            "frost_0c": int(min(temps) <= 0.0),
            "frost_m2c": int(min(temps) <= -2.0),
        })

    out_dir = Path("data/processed/senamhi")
    out_dir.mkdir(parents=True, exist_ok=True)
    out_csv = out_dir / "senamhi_daily_external_validation.csv"
    fields = list(daily[0])
    with out_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(daily)
    meta_csv = out_dir / "senamhi_station_metadata.csv"
    with meta_csv.open("w", newline="", encoding="utf-8") as handle:
        fields_meta = ["station", "latitude", "longitude", "elevation_m", "department", "province", "district", "network"]
        writer = csv.DictWriter(handle, fieldnames=fields_meta)
        writer.writeheader()
        writer.writerows(metadata.values())
    print(f"Wrote {len(daily)} daily station records to {out_csv}")
    print(f"Wrote {len(metadata)} station metadata records to {meta_csv}")


if __name__ == "__main__":
    main()
