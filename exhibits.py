"""Build the manuscript displays exclusively from distributable aggregate results."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from reportlab.lib import colors
from reportlab.lib.units import mm
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.utils import simpleSplit

ROOT=Path(__file__).resolve().parent
R=ROOT/"results"
NAMES={"Azangaro":"Azángaro","Yunguyo":"Tahuaco–Yunguyo","Crucero_Alto":"Crucero Alto"}
MEAS=["rmse","crps","bs0","bs2"]
INK="#18323d"; BLUE="#075c72"; GRAY="#536872"; BRICK="#a54631"; GRID="#d4dfe1"
def rgb(s): return colors.HexColor(s)
def text(c,x,y,t,size=9,where="left",color=INK,bold=False):
    c.setFont("Helvetica-Bold" if bold else "Helvetica",size)
    c.setFillColor(rgb(color))
    getattr(c,{"left":"drawString","right":"drawRightString","center":"drawCentredString"}[where])(x,y,str(t))
def line(c,x0,y0,x1,y1,color=GRID,width=.6):
    c.setStrokeColor(rgb(color));c.setLineWidth(width);c.line(x0,y0,x1,y1)
def dot(c,x,y,r,color):
    c.setFillColor(rgb(color));c.circle(x,y,r,stroke=0,fill=1)
def write_rows(folder,key,rows):
    (folder/(key+".tex")).write_text("\n".join(" & ".join(map(str,r))+r" \\" for r in rows)+"\n"+r"\bottomrule"+"\n",encoding="utf8")
def f3(v): return f"{v:.3f}"
def pct(v): return f"{100*v:.1f}"
def label(s):return NAMES.get(s,s).replace("–","--")

def tables(paper):
    p=pd.read_csv(R/"pooled.csv"); s=pd.read_csv(R/"station.csv")
    e=pd.read_csv(R/"equal_station.csv")
    pairs=pd.read_csv(R/"paired_intervals.csv")
    v=p[p.window=="all"].copy()
    v["order"]=v.model.map({"ridge":0,"persistence":1,"climatology":2,"gam":3})
    v=v.sort_values(["horizon_days","order"])
    write_rows(paper,"t_models",[[r.horizon_days,("GAM" if r.model=="gam" else r.model.capitalize()),f"{r.n:,}",*map(f3,[r.rmse,r.crps,r.bs0,r.bs2]),pct(r.cover)] for r in v.itertuples()])
    v=s.query("window=='all' and model=='ridge' and horizon_days==1")
    write_rows(paper,"t_sites",[[label(r.station),f"{r.n:,}",*map(f3,[r.rmse,r.crps,r.bs0,r.bs2]),pct(r.event0),pct(r.cover)] for r in v.itertuples()])
    write_rows(paper,"t_macro",[[r.horizon_days,r.aggregation.capitalize(),*map(f3,[r.rmse,r.crps,r.bs0,r.bs2])] for r in e.query("window=='all' and model=='ridge'").sort_values(["horizon_days","aggregation"]).itertuples()])
    v=pd.read_csv(R/"year_all.csv").query("model=='ridge' and horizon_days==1")
    write_rows(paper,"t_year",[[str(r.year)+("*" if r.year==2026 else ""),r.sites,f"{r.n:,}",*map(f3,[r.rmse,r.crps,r.bs0,r.bs2]),pct(r.cover)] for r in v.itertuples()])
    labs={"JJA":"June--August","partial_2026":"2026 to 29 Nov.","through_2025":"2017--2025"}
    v=p.query("model=='ridge' and window!='all'")
    write_rows(paper,"t_subset",[[labs[r.window],r.horizon_days,f"{r.n:,}",*map(f3,[r.rmse,r.crps,r.bs0,r.bs2]),pct(r.cover)] for r in v.itertuples()])
    v=pairs.query("block==14 and model=='ridge'").set_index(["days","metric"])
    def interval(r,precision=4):return f"\u0024{r.delta:.{precision}f}\\;[{r.lower:.{precision}f},{r.upper:.{precision}f}]\u0024"
    write_rows(paper,"t_boot",[[h,*[interval(v.loc[h,k],3) for k in ["rmse","crps","bs0","bs2"]]] for h in [1,3,5]])
    meta=pd.read_csv(R/"locations.csv",dtype={"legacy_id":str,"current_id":str})
    q=pd.read_csv(R/"availability_qc.csv").query("horizon_days==1")
    v=meta.merge(q,on="station").sort_values("station")
    write_rows(paper,"t_catalog",[[label(r.station),r.legacy_id,r.current_id,f"{r.latitude:.5f}",f"{r.longitude:.5f}",int(r.elevation_m),r.accepted,f"{r.issue_pct:.1f}"] for r in v.itertuples()])
    for h in [1,3,5]:
        v=s.query("window=='all' and model=='ridge' and horizon_days==@h")
        write_rows(paper,f"s_station{h}",[[label(r.station),f"{r.n:,}",*map(f3,[r.rmse,r.crps,r.bs0,r.bs2]),pct(r.cover),pct(r.below),pct(r.above),f"{r.width:.2f}"] for r in v.itertuples()])
        for window in ["all","JJA"]:
            v=pd.read_csv(R/("year_"+window+".csv")).query("model=='ridge' and horizon_days==@h")
            write_rows(paper,f"s_year_{window}{h}",[[str(r.year)+("*" if r.year==2026 else ""),r.sites,f"{r.n:,}",*map(f3,[r.rmse,r.crps,r.bs0,r.bs2]),pct(r.cover)] for r in v.itertuples()])
    for model in ["ridge","gam"]:
        v=pairs[pairs.model.eq(model)].set_index(["days","block","metric"])
        for h in [1,3,5]:
            write_rows(paper,f"s_boot_{model}{h}",[[block,*[interval(v.loc[h,block,k]) for k in MEAS]] for block in [7,14,28]])

def reliability(folder):
    d=pd.read_csv(R/"reliability.csv").query("model=='ridge'")
    c=Canvas(str(folder/"reliability.pdf"),pagesize=(485,341),invariant=1)
    for row,t in enumerate([0,-2]):
        for col,h in enumerate([1,3,5]):
            x=40+col*153;y=199-row*157;side=105
            text(c,x,y+side+11,f"h = {h}"+"  |  "+("0 °C" if t==0 else "−2 °C").replace("−","-"),10,bold=True)
            for k,lab in [(0,"0"),(.5,"0.5"),(1,"1")]:
                line(c,x+side*k,y,x+side*k,y+side);line(c,x,y+side*k,x+side,y+side*k)
                text(c,x+side*k,y-12,lab,8,"center");text(c,x-5,y+side*k-2,lab,8,"right")
            line(c,x,y,x+side,y+side,GRAY,.8)
            rows=d[(d.threshold==t)&(d.horizon_days==h)].sort_values("bin")
            prev=None
            for r in rows.itertuples():
                xx,yy=x+side*r.forecast,y+side*r.observed
                if prev:line(c,*prev,xx,yy,BLUE,1.45)
                dot(c,xx,yy,1.2+.052*np.sqrt(r.n),BLUE);prev=xx,yy
    c.saveState();c.translate(9,183);c.rotate(90);text(c,0,0,"Observed event frequency",9,"center");c.restoreState()
    text(c,235,8,"Mean forecast probability",9,"center")
    c.save()

def station_figure(folder):
    d=pd.read_csv(R/"station.csv").query("window=='all' and horizon_days==1")
    p=d.pivot(index="station",columns="model",values="rmse").sort_values("ridge")
    coverage=d[d.model=="ridge"].set_index("station").cover
    c=Canvas(str(folder/"transfer.pdf"),pagesize=(481,233),invariant=1)
    text(c,93,217,"RMSE at h = 1 (°C)",10,bold=True)
    text(c,330,217,"90% interval coverage (%)",10,bold=True)
    x1=lambda x:96+(x-1)*72
    x2=lambda x:325+(x-.65)*370
    for a in [1,2,3,4]:
        line(c,x1(a),29,x1(a),199);text(c,x1(a),17,str(a),8,"center")
    for a in [.7,.8,.9,1]:
        line(c,x2(a),29,x2(a),199,BRICK if a==.9 else GRID);text(c,x2(a),17,str(int(100*a)),8,"center")
    for j,(site,r) in enumerate(p.iterrows()):
        y=193-j*15.2
        text(c,88,y-3,NAMES.get(site,site),8.5,"right")
        line(c,x1(r.ridge),y,x1(r.persistence),y,GRAY,1)
        dot(c,x1(r.persistence),y,2.7,BRICK);dot(c,x1(r.ridge),y,3.1,BLUE)
        dot(c,x2(coverage[site]),y,3.1,BLUE)
    dot(c,98,4,2.6,BLUE);text(c,105,1,"Ridge",8)
    dot(c,150,4,2.6,BRICK);text(c,157,1,"Persistence",8)
    c.save()

TITLE="Forecasting frost and minimum temperature across stations in the Peruvian Altiplano"
def graphical(folder):
    # 50 by 60 mm at final publication size.
    w,h=50*mm,60*mm
    c=Canvas(str(folder/"graphical_abstract.pdf"),pagesize=(w,h),invariant=1)
    yy=h-10
    for t in simpleSplit(TITLE,"Helvetica-Bold",8.2,w-10):
        text(c,5,yy,t,8.2,bold=True);yy-=9.2
    yy-=4;text(c,5,yy,"Temperature error (RMSE, °C)",7.1)
    v=pd.read_csv(R/"pooled.csv").query("window=='all'").set_index(["model","horizon_days"])
    for j,dh in enumerate([1,3,5]):
        y=yy-16-j*20
        text(c,5,y-2,f"h={dh}",7.3)
        for k,(m,color) in enumerate([("persistence",BRICK),("ridge",BLUE)]):
            val=v.loc[(m,dh),"rmse"];py=y+4-6*k
            c.setFillColor(rgb(color));c.rect(22,py,val*23,4.2,fill=1,stroke=0)
            text(c,25+val*23,py-1,f"{val:.2f}",6.1)
    y=yy-70
    dot(c,8,y,2.1,BLUE);text(c,13,y-2,"Ridge",6.9)
    dot(c,47,y,2.1,BRICK);text(c,52,y-2,"Persistence",6.9)
    abstract="Across eleven stations, Ridge reduced error one, three and five observation dates ahead. Forecast intervals varied in reliability by site."
    y-=12
    for t in simpleSplit(abstract,"Helvetica",7.2,w-11):
        text(c,5,y,t,7.2);y-=8.6
    c.save()
    (folder/"graphical_abstract.txt").write_text(TITLE+"\n\n"+abstract+"\n",encoding="utf8")


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("destination",type=Path)
    folder=ap.parse_args().destination
    folder.mkdir(exist_ok=True,parents=True)
    tables(folder)
    reliability(folder)
    station_figure(folder)
    graphical(folder)
    from supplement import generate
    generate(folder)

