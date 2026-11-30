"""Typeset detailed verification and draw conditional reliability directly from summary CSVs."""
from pathlib import Path
import numpy as np
import pandas as pd
from reportlab.pdfgen.canvas import Canvas
from exhibits import R, NAMES, label, text, dot, line, BLUE, BRICK, GRAY, GRID, f3, pct

H = [1, 3, 5]
SEASONS = ["DJF", "MAM", "JJA", "SON"]
MODELS = {"ridge":"Ridge","gam":"GAM","persistence":"Persistence","climatology":"Regional climatology"}


def table(headers, rows, aligns=None):
    alignment = aligns or "l"+"r"*(len(headers)-1)
    lines = [r"\begin{center}\begin{tabular}{"+alignment+r"}\toprule", " & ".join(headers)+r" \\\midrule"]
    for row in rows:
        assert len(row)==len(headers)
        lines.append(" & ".join(map(str,row))+r" \\")
    lines.append(r"\bottomrule\end{tabular}\end{center}")
    return "\n".join(lines)


def head(title):
    return r"\clearpage\section*{"+title+"}"


def reliability_figures(folder):
    d = pd.read_csv(R/"conditional_reliability_bins.csv").query("model=='ridge'")
    for season in SEASONS:
        for cut in [0,-2]:
            data = d[(d.season==season)&(d.threshold==cut)]
            filename=f"curves_{season}_{abs(cut)}.pdf"
            c=Canvas(str(folder/filename),pagesize=(475,552),invariant=1)
            for i,site in enumerate(sorted(data.station.unique())):
                x = 30+148*(i%3)
                y = 428-129*(i//3)
                side=85
                text(c,x,y+side+7,NAMES.get(site,site),9.5,bold=True)
                for k in [0,.5,1]:
                    line(c,x+k*side,y,x+k*side,y+side)
                    line(c,x,y+k*side,x+side,y+k*side)
                    text(c,x+k*side,y-10,str(k),7,"center")
                    text(c,x-4,y+k*side-2,str(k),7,"right")
                line(c,x,y,x+side,y+side,GRAY,.65)
                for h,color,shape in [(1,BLUE,'dot'),(3,BRICK,'x'),(5,'#615388','box')]:
                    previous=None
                    for r in data[(data.station==site)&(data.horizon_days==h)].sort_values("bin").itertuples():
                        if r.n<10:
                            previous=None
                            continue
                        xx,yy=x+r.forecast*side,y+r.observed*side
                        if previous and r.bin==previous[2]+1:
                            line(c,previous[0],previous[1],xx,yy,color,.75)
                        if shape=="dot": dot(c,xx,yy,1.7,color)
                        elif shape=="x":
                            line(c,xx-1.8,yy-1.8,xx+1.8,yy+1.8,color,.9)
                            line(c,xx+1.8,yy-1.8,xx-1.8,yy+1.8,color,.9)
                        else:
                            for dx in [-1.6,1.6]:line(c,xx+dx,yy-1.6,xx+dx,yy+1.6,color,.7)
                            for dy in [-1.6,1.6]:line(c,xx-1.6,yy+dy,xx+1.6,yy+dy,color,.7)
                        previous=(xx,yy,r.bin)
            for j,(h,col,sign) in enumerate([(1,BLUE,"circle"),(3,BRICK,"cross"),(5,"#615388","square")]):
                text(c,330,107-j*14,f"h = {h}   ({sign})",9,color=col)
            text(c,233,8,"Mean forecast probability",9,"center")
            c.saveState(); c.translate(8,284);c.rotate(90);text(c,0,0,"Observed event frequency",9,"center");c.restoreState()
            c.save()


def generate(folder):
    reliability_figures(folder)
    site=pd.read_csv(R/"station.csv").query("window=='all'")
    annual=pd.read_csv(R/"year_all.csv")
    winter=pd.read_csv(R/"year_JJA.csv")
    chunks=[]
    scores=["RMSE","CRPS",r"BS$_0$",r"BS$_{-2}$"]
    for i,(key,name) in enumerate(MODELS.items(),1):
        chunks.append(head(f"S1.{i} Station verification for {name}"))
        chunks.append(r"Matched cases, 2017 through 29 November 2026. Cov., Below and Above are percentages relative to the nominal 90\% interval. Width is its mean full width in $^\circ$C.")
        for h in H:
            d=site[(site.model==key)&(site.horizon_days==h)]
            chunks.append(r"\subsection*{$h="+str(h)+"$}")
            rows=[[label(r.station),f"{r.n:,}",*map(f3,[r.rmse,r.crps,r.bs0,r.bs2]),*map(pct,[r.cover,r.below,r.above]),f"{r.width:.2f}"] for r in d.itertuples()]
            chunks.append(table(["Station","Cases",*scores,"Cov.","Below","Above","Width"],rows))
    for i,(key,name) in enumerate(MODELS.items(),1):
        for window,frame in [("All months",annual),("June--August",winter)]:
            chunks.append(head(f"S2.{i} Annual verification for {name}"))
            chunks.append(window+r". The asterisk marks the partial calendar year ending on 29 November 2026. All three winter months precede the cutoff.")
            for h in H:
                d=frame[(frame.model==key)&(frame.horizon_days==h)]
                chunks.append(r"\subsection*{$h="+str(h)+"$}")
                rows=[[str(r.year)+("*" if r.year==2026 else ""),r.sites,f"{r.n:,}",*map(f3,[r.rmse,r.crps,r.bs0,r.bs2]),pct(r.cover)] for r in d.itertuples()]
                chunks.append(table(["Year","Sites","Cases",*scores,r"Cov. (\%)"],rows))
    pairs=pd.read_csv(R/"paired_intervals.csv").set_index(["model","days","metric","block"])
    chunks.append(head("S3. Paired score differences"))
    chunks.append(r"Each difference is the first model's score minus the second's. Negative values favour the first model. Each interval uses 5,000 paired moving-block replicates of calendar dates. Blocks of 14 dates give the primary pointwise 95\% interval. Blocks of 7 and 28 dates assess sensitivity. Endpoints are printed to five decimals to retain small Brier-score differences.")
    def signed(x):return f"\u0024{x:.5f}\u0024"
    for model,name in [("ridge","Ridge minus persistence"),("gam","GAM minus Ridge")]:
        chunks.append(r"\subsection*{"+name+"}")
        rows=[]
        for h in H:
            for metric,lab in zip(["rmse","crps","bs0","bs2"],scores):
                r=pairs.loc[(model,h,metric,14)]
                intervals=[]
                for block in [7,14,28]:
                    b=pairs.loc[(model,h,metric,block)]
                    intervals.append(f"\u0024[{b.lower:.5f},{b.upper:.5f}]\u0024")
                rows.append([h,lab,signed(r.delta),*intervals])
        chunks.append(r"{\footnotesize\setlength{\tabcolsep}{4pt}"+table(["$h$","Score",r"$\Delta$","7 dates","14 dates","28 dates"],rows)+"}")
    res=pd.read_csv(R/"conditional_residuals.csv").query("model=='ridge'")
    rel=pd.read_csv(R/"conditional_reliability.csv").query("model=='ridge'")
    chunks.append(head("S4. Distribution of Ridge residuals"))
    chunks.append(r"Residuals are observed minima minus the calibrated mean ($^\circ$C). The quantiles are empirical. SD$_z$ is the residual standard deviation divided by the fold's fitted scale. Kurt. is excess kurtosis (Gaussian reference 0). The final column is the percentage with $|z|>3$ (Gaussian reference 0.27\%).")
    for h in H:
        data=res[(res.horizon_days==h)&(res.season=="All")]
        chunks.append(r"\subsection*{$h="+str(h)+"$}")
        rows=[[label(r.station),*[f"{a:.2f}" for a in [r.mean_error,r.sd_error,r.sd_z,r.q025,r.median,r.q975,r.skew,r.excess_kurt]],pct(r.outside3)] for r in data.itertuples()]
        chunks.append(table(["Station","Mean","SD",r"SD$_z$","2.5\\%","Median","97.5\\%","Skew","Kurt.",r"$|z|>3$"],rows))
    for h in H:
        chunks.append(head(r"S5. Seasonal uncertainty at $h="+str(h)+"$"))
        chunks.append(r"Coverage and miss rates are percentages of the listed cases. Coverage refers to the 90\% interval. For each frost threshold, ECE is the case-weighted mean absolute difference between forecast probability and observed frequency across the ten probability bins, in percentage points. It depends on bin size and sample size.")
        for season in SEASONS:
            d=res[(res.horizon_days==h)&(res.season==season)]
            e=rel[(rel.horizon_days==h)&(rel.season==season)].pivot(index="station",columns="threshold",values="ece")
            rows=[[label(r.station),r.n,pct(r.coverage),pct(r.below),pct(r.above),pct(e.loc[r.station,0]),pct(e.loc[r.station,-2])] for r in d.itertuples()]
            chunks.append(r"\textbf{"+season+"}"+r"{\scriptsize"+table(["Station","Cases","Coverage","Below","Above",r"ECE$_0$",r"ECE$_{-2}$"],rows)+"}")
    for season in SEASONS:
        for cut in [0,-2]:
            chunks.append(head(r"S6. Ridge reliability in "+season+r" at $"+str(cut)+r"^\circ$C"))
            chunks.append(r"Within each station, the diagonal marks perfect agreement. Points show bins with at least ten cases. Lines connect adjacent displayed bins. All occupied bins, including smaller bins, contribute to S5 and are available with counts and event totals in the archive.")
            chunks.append(r"\begin{center}\includegraphics[width=.93\linewidth]{curves_"+f"{season}_{abs(cut)}"+r".pdf}\end{center}")
    chunks.append(head("S7. Historical test of seasonal scale"))
    chunks.append(r"The point model used other stations in 2000--2010. The bias and scales used only other stations' 2011 residuals. The table pools held-out stations' 2012 outcomes. Both rules used the same calibrated mean. Width and CRPS are in $^\circ$C. Coverage and CRPS describe different properties of the forecast distribution.")
    pilot=pd.read_csv(R/"historical_scale_pooled.csv")
    for h in H:
        chunks.append(r"\subsection*{$h="+str(h)+"$}")
        rows=[]
        for s in ["All",*SEASONS]:
            d=pilot[(pilot.h==h)&(pilot.season==s)].set_index("rule")
            a,b=d.loc["constant"],d.loc["seasonal"]
            rows.append([s,int(a.n),pct(a.coverage),pct(b.coverage),f"{a.width:.2f}",f"{b.width:.2f}",f3(a.crps),f3(b.crps)])
        chunks.append(table(["Season","Cases",r"Cov.$_c$ (\%)",r"Cov.$_s$ (\%)",r"Width$_c$",r"Width$_s$",r"CRPS$_c$",r"CRPS$_s$"],rows))
    chunks.append(r"$c$ denotes constant scale and $s$ seasonal scale. Fold-specific calibration sample sizes and scales, and 2012 scores by station, are included in the numerical archive.")
    (folder/"detail_sections.tex").write_text("\n\n".join(chunks)+"\n",encoding="utf8")

