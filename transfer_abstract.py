"""Vector workflow at journal size, with the same numeric source as the article."""
from pathlib import Path
from reportlab.lib.colors import HexColor
from reportlab.lib.units import mm
from reportlab.pdfgen.canvas import Canvas

TITLE = "Forecasting frost and minimum temperature across stations in the Peruvian Altiplano"


def render(folder, pooled):
    w, h = 50*mm, 60*mm
    c = Canvas(str(folder/"graphical_abstract.pdf"), pagesize=(w,h), invariant=1)
    c.setTitle(TITLE)
    c.setAuthor("")
    ink, light, teal, secondary = "#153444", "#E7F2F2", "#126776", "#506471"
    def word(x,y,value,size=7.25,bold=False,color=ink):
        c.setFillColor(HexColor(color))
        c.setFont("Helvetica-Bold" if bold else "Helvetica",size)
        c.drawString(x,h-y,value)
    def arrow(x,y1,y2):
        c.setStrokeColor(HexColor(teal));c.setLineWidth(.9)
        c.line(x,h-y1,x,h-y2)
        c.line(x-1.8,h-y2+2.4,x,h-y2)
        c.line(x+1.8,h-y2+2.4,x,h-y2)
    def box(y,height):
        c.setFillColor(HexColor(light))
        c.roundRect(5,h-y-height,w-10,height,2.7,fill=1,stroke=0)
    for i,t in enumerate(["Forecasting frost and minimum","temperature across stations in","the Peruvian Altiplano"]):
        word(5,10+8.7*i,t,8.0,True)
    box(34,26)
    word(9,44,"Other stations",7.8,True,teal)
    word(9,53.5,"Ridge fit and residual calibration",7.1)
    arrow(13,60,67)
    box(68,26)
    word(9,78,"Held-out station",7.8,True,teal)
    word(9,87.5,"14 local daily minima + season",7.1)
    arrow(13,94,101)
    box(102,26)
    word(9,112,"Forecast 1, 3, 5 dates ahead",7.6,True,teal)
    word(9,121.5,"Tmin and frost probabilities",7.05)
    arrow(13,128,135)
    word(6,144,"Verify against station readings",7.6,True)
    v=pooled.query("window=='all' and horizon_days==1").set_index("model")
    ridge,base=v.loc["ridge","rmse"],v.loc["persistence","rmse"]
    word(6,154,f"Ridge {ridge:.2f} vs persistence {base:.2f} °C",7.0,color=secondary)
    word(6,163,"RMSE at h = 1 / Brier at 0 and -2 °C",6.9,color=secondary)
    c.save()
    caption=(f"Across eleven stations, Ridge reduced first-target temperature RMSE from {base:.2f} to {ridge:.2f} °C. "
             "Forecast intervals varied in coverage by station.")
    (folder/"graphical_abstract.txt").write_text(TITLE+"\n\n"+caption+"\n",encoding="utf8")

