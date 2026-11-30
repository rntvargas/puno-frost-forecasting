"""Replay historical and recent forecasts in a new work directory with user-supplied QC files."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

import pandas as pd

ROOT=Path(__file__).resolve().parent
def run(folder, *args):
    subprocess.run([sys.executable,*map(str,args)],cwd=folder,check=True)
def digest(payload):
    return hashlib.sha256(json.dumps(payload,sort_keys=True,separators=(",",":"),ensure_ascii=True).encode()).hexdigest()

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--qc",type=Path,required=True)
    ap.add_argument("--work",type=Path,required=True)
    ap.add_argument("--cache",type=Path,help="Previously downloaded monthly archive (respuestas)")
    opt=ap.parse_args()
    work=opt.work.resolve()
    work.mkdir(parents=True,exist_ok=False)
    historical=work/"historical"; recent=work/"recent"
    shutil.copytree(ROOT/"pipeline"/"historical",historical)
    shutil.copytree(ROOT/"pipeline"/"recent",recent)
    raw=historical/"data/raw/senamhi";raw.mkdir(parents=True)
    for r in pd.read_csv(ROOT/"inputs/historical_checksums.csv",dtype=str).itertuples():
        f=next((f for f in opt.qc.glob("qc*.txt") if f.name.startswith(r.prefix)),None)
        if not f or hashlib.sha256(f.read_bytes()).hexdigest()!=r.sha256:
            raise ValueError(f"Missing or changed historical file {r.prefix}")
        shutil.copyfile(f,raw/f.name)
    histdata=historical/"data/processed/senamhi"
    run(historical,"-c","from normalize_senamhi import write_puno_qc_outputs;write_puno_qc_outputs()")
    for script in ("observed_temporal_experiment.py","observed_spatial_experiment.py","compare_frost_gam.py"):
        run(historical,script)
    shutil.copyfile(histdata/"senamhi_daily_puno_observed.csv",recent/"historico_v6.csv")
    shutil.copyfile(historical/"data/processed/observed_gam_v1/predictions.csv.gz",recent/"predicciones_v6.csv.gz")
    if opt.cache:
        shutil.copytree(opt.cache,recent/"respuestas")
    run(recent,"descargar.py")
    for r in pd.read_csv(ROOT/"inputs/months.csv",dtype=str).itertuples():
        f=recent/"respuestas"/r.station_id/(r.year_month+".json")
        if digest(json.loads(f.read_bytes())["data"])!=r.data_sha256:
            raise ValueError(f"Provider revised the frozen series: {r.station_id} {r.year_month}")
    run(recent,"normalizar.py")
    run(recent,"validar.py")
    # Generate new summaries apart from the reference CSVs distributed with the repository.
    for script in ["evaluate.py","audit.py","exhibits.py","diagnostics.py","supplement.py","transfer_abstract.py","station_network.py"]:
        shutil.copyfile(ROOT/script,work/script)
    run(work,"evaluate.py",recent/"resultados/pronosticos_recientes.csv.gz")
    run(work,"audit.py",recent)
    run(work,"diagnostics.py",recent/"historico_v6.csv",recent/"modelos",recent/"resultados/pronosticos_recientes.csv.gz")
    for f in sorted((ROOT/"results").glob("*.csv")):
        actual=pd.read_csv(work/"results"/f.name)
        pd.testing.assert_frame_equal(actual,pd.read_csv(f),check_exact=False,atol=1e-7,rtol=1e-7)
    run(work,"exhibits.py",work/"displays")
    print("All distributed numerical tables reproduced.")

if __name__=="__main__":main()

