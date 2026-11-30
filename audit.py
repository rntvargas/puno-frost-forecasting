"""Count mutually exclusive quality flags and audit station identification."""
import argparse
import json
import time
from pathlib import Path
from urllib.request import urlopen
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
def audit(source,online):
    OUT.mkdir(exist_ok=True)
    cat=pd.DataFrame(json.loads((source/"respuestas/catalogo.json").read_bytes())["data"])
    sites=pd.read_csv(source/"resultados/estaciones.csv",dtype={"station_code":str,"station_id":str})
    simple=pd.read_csv(source/"seleccion.csv",dtype={"station_code":str}).set_index("station_code")
    locations=[]
    for s in sites.itertuples():
        c=cat[(cat.stationId==s.station_id)&(cat.legacyStationId==s.station_code)].iloc[0]
        url="https://servicios.senamhi.gob.pe/api/station/stations/"+s.station_id
        if online:
            with urlopen(url,timeout=20) as resp: r=json.load(resp)["data"]
            for key in ["name","legacyStationId","stationId","latitude","longitude","altitude"]:
                assert r[key]==c[key],(s.station,key)
            time.sleep(1)
        lat,lon,elev=map(float,[c.latitude,c.longitude,c.altitude])
        np.testing.assert_allclose([lat,lon,elev],[s.latitude,s.longitude,s.elevation_m],atol=1e-8)
        for key,value in [("latitude",lat),("longitude",lon)]:
            dms=sum(float(c[key+k])/den for k,den in [("Degrees",1),("Minutes",60),("Seconds",3600)])
            assert abs(abs(value)-dms)<.0002,(s.station,key,value,dms)
        legacy=simple.loc[s.station_code]
        locations.append([s.station,s.station_code,s.station_id,lat,lon,elev,lat-legacy.latitude,lon-legacy.longitude,elev-legacy.elevation_m,url])
    meta=pd.DataFrame(locations,columns=["station","legacy_id","current_id","latitude","longitude","elevation_m","delta_lat_vs_benchmark","delta_lon_vs_benchmark","delta_elev_vs_benchmark_m","official_station_record"])
    meta.to_csv(OUT/"locations.csv",index=False)
    obs=pd.read_csv(source/"resultados/observaciones_recientes.csv",parse_dates=["date"])
    rawmin,rawmax=obs.tmin_reported_c,obs.tmax_reported_c
    flags=np.select([rawmin.isna(),~rawmin.between(-40,40),rawmax.between(-40,50)&rawmin.gt(rawmax)],["missing","outside_range","min_gt_max"],default="accepted")
    assert (flags==obs.tmin_qc).all()
    dup=obs.duplicated(["station","date"])
    assert not dup.any()
    qs=pd.crosstab(obs.station,flags).reindex(columns=["accepted","missing","outside_range","min_gt_max"],fill_value=0)
    qs["duplicate_keys"]=dup.groupby(obs.station).sum()
    availability=pd.read_csv(source/"resultados/disponibilidad_pronostico.csv")
    df=availability.merge(qs,on="station",validate="many_to_one")
    df["published_rows"]=df.accepted+df.missing+df.outside_range+df.min_gt_max
    df["no_published_row"]=df.calendar_days-df.published_rows
    df["missing_history"]=df.calendar_days-df.history_available
    df["target_absent_after_valid_history"]=df.history_available-df.verified
    df["observed_target_lost_to_history"]=df.accepted-df.verified
    df["issue_pct"]=100*df.history_available/df.calendar_days
    df["verified_pct"]=100*df.verified/df.calendar_days
    df.to_csv(OUT/"availability_qc.csv",index=False)
    cov=pd.read_csv(source/"resultados/cobertura_anual.csv")
    cov.to_csv(OUT/"annual_observation_counts.csv",index=False)
    # All-cause availability directly reconciles with the unique ridge verification keys.
    station=pd.read_csv(OUT/"station.csv").query("window=='all' and model=='ridge'")
    check=df.merge(station,on=["station","horizon_days"],validate="one_to_one")
    assert (check.verified==check.n).all() and len(check)==33

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("source",type=Path)
    ap.add_argument("--online",action="store_true",help="Verify frozen coordinates and elevation against individual live station records")
    opts=ap.parse_args()
    audit(opts.source,opts.online)

