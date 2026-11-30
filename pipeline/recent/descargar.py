"""Cache official station catalogue, available periods and monthly readings."""
import csv
import hashlib
import json
import time
from datetime import date, datetime, timezone
from pathlib import Path
from urllib.request import Request, urlopen

HERE = Path(__file__).resolve().parent
RAW = HERE / "respuestas"
BASE = "https://servicios.senamhi.gob.pe/api/station/stations"
CUTOFF = date(2026, 11, 29)
EARLIEST = "201601"
LAST_MONTH = CUTOFF.strftime("%Y%m")
LAST_REQUEST = 0.0


def fetch(path, url):
    global LAST_REQUEST
    if not path.exists():
        for attempt in range(4):
            time.sleep(max(0.0, 1.02 - (time.monotonic() - LAST_REQUEST)))
            LAST_REQUEST = time.monotonic()
            try:
                with urlopen(Request(url, headers={"Accept": "application/json"}), timeout=30) as response:
                    content = response.read()
                if not json.loads(content)["status"]:
                    raise ValueError("Response did not report success")
                path.parent.mkdir(parents=True, exist_ok=True)
                tmp = path.with_suffix(".tmp")
                tmp.write_bytes(content)
                tmp.replace(path)
                break
            except (OSError, ValueError):
                if attempt == 3:
                    raise
                time.sleep(2 ** attempt)
    return json.loads(path.read_bytes())["data"]


def main():
    catalog = fetch(RAW / "catalogo.json", BASE)
    with (HERE / "seleccion.csv").open(encoding="utf-8-sig") as stream:
        legacy = {r["station_code"]: r["station"] for r in csv.DictReader(stream)}
    selected = [s for s in catalog if s["legacyStationId"] in legacy and s["subTypeId"] == "C" and s["departmentId"] == "21"]
    assert len(selected) == len({s["legacyStationId"] for s in selected}) == len(legacy)
    jobs = []
    for station in selected:
        code = station["stationId"]
        periods = fetch(RAW / code / "periodos.json", f"{BASE}/{code}/periods")
        months = sorted({p["id"] for p in periods if EARLIEST <= p["id"] <= LAST_MONTH})
        print(station["name"],code,len(months),months[:1],months[-1:],flush=True)
        jobs.extend((month, code) for month in months)
    # Retrieve recent and older months in alternating years for early coverage audits.
    jobs.sort(key=lambda row: (-int(row[0][:4]), int(row[0][4:]), row[1]))
    failures = []
    manifest = []
    for index, (month, code) in enumerate(jobs,1):
        path = RAW / code / (month + ".json")
        url = f"{BASE}/{code}/readings?period={month}"
        try:
            fetch(path, url)
            manifest.append((code, month, url, hashlib.sha256(path.read_bytes()).hexdigest()))
        except (OSError,ValueError) as exc:
            failures.append((code, month, str(exc)))
        if index % 100 == 0 or index == len(jobs):
            print(index, "/", len(jobs), "months processed;", len(failures), "failed", flush=True)
    with (HERE / "manifiesto.csv").open("w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out)
        writer.writerow(("station_id","year_month","url","sha256"))
        writer.writerows(manifest)
    if failures:
        raise RuntimeError(failures)


if __name__ == "__main__":
    main()
