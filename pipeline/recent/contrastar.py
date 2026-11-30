"""Compare the frozen API archive with the visible portal and a dated bulletin."""
import argparse
import json
import re
import time
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE/"resultados"
WIDGET = "https://www.senamhi.gob.pe/mapas/mapa-estaciones-ms/map_red_graf.php?cod="
BULLETIN = "https://sinia.minam.gob.pe/sites/default/files/siar-puno/archivos/public/docs/datos_dz_puno_2019_julio_13_3.pdf"


def read_visible_series():
    stations = json.loads((HERE/"respuestas/catalogo.json").read_bytes())["data"]
    legacy = set(pd.read_csv(HERE/"seleccion.csv",dtype=str).station_code)
    records = []
    for row in stations:
        if row["legacyStationId"] not in legacy or row["subTypeId"] != "C":
            continue
        url = WIDGET+row["stationId"]
        with urlopen(url,timeout=30) as result:
            html = result.read().decode("utf-8",errors="replace")
        dates = re.search(r"var\s+categorias\s*=\s*(\[[^\]]*\])",html)
        temperatures = re.search(r"name:\s*'Temp\. min'(?:(?!name:).)*?data:\s*(\[[^\]]*\])",html,re.S)
        if dates and temperatures:
            days = json.loads(dates[1])
            values = json.loads(temperatures[1])
            assert len(days) == len(values)
            for day,value in zip(days,values):
                if value is not None and day <= "2026-11-29":
                    records.append((row["stationId"],day,value,url,"station_chart"))
        time.sleep(1.02)
    # Regional bulletin: Tmin labelled 13 July (Tmax and rainfall labelled 12 July).
    records.extend([("114041","2019-07-13",-4.8,BULLETIN,"bulletin"),
                    ("116026","2019-07-13",-14.0,BULLETIN,"bulletin")])
    df = pd.DataFrame(records,columns=["station_id","date","comparison_tmin_c","source_url","channel"])
    df.to_csv(HERE/"control_fuentes.csv",index=False)


def compare():
    check = pd.read_csv(HERE/"control_fuentes.csv",dtype={"station_id":str})
    observed = pd.read_csv(OUT/"observaciones_recientes.csv",dtype={"station_id":str})
    tests = check.merge(observed[["station","station_id","date","tmin_c"]],on=["station_id","date"],how="left",validate="many_to_one")
    tests["difference_c"] = tests.tmin_c - tests.comparison_tmin_c
    tests["status"] = np.select([tests.tmin_c.isna(),tests.difference_c.abs().le(.05+1e-9)],["unavailable","match"],default="difference")
    tests.to_csv(OUT/"contraste_fuentes.csv",index=False)
    print(tests.groupby(["channel","status"]).size().to_string())


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--capturar",action="store_true",help="Capture the currently visible chart values")
    opt = cli.parse_args()
    if opt.capturar:
        read_visible_series()
    if (OUT/"observaciones_recientes.csv").exists():
        compare()
