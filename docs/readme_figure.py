"""Render the README figure from two published CSVs. Run from any directory."""
from io import BytesIO
from pathlib import Path
import csv
import math

import pypdfium2 as pdfium
from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

DOCS = Path(__file__).resolve().parent
RESULTS = DOCS.parent / "results"
NAMES = {"Azangaro": "Azángaro", "Crucero_Alto": "Crucero Alto", "Yunguyo": "Tahuaco–Yunguyo"}
BG = "#122942"
INK = "#F4F8FB"
MUTED = "#BDD0E0"
GRID = "#36516A"
AMBER = "#FFC987"
ICE = "#7DE4DF"
W, H = 980, 495


def records(name):
    with (RESULTS / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def main():
    coverage = {r["station"]: 100 * float(r["cover"]) for r in records("station.csv")
                if r["model"] == "ridge" and r["window"] == "all" and r["horizon_days"] == "1"}
    sites = records("locations.csv")
    assert len(coverage) == len(sites) == 11 and set(coverage) == {s["station"] for s in sites}
    buf = BytesIO()
    c = Canvas(buf, pagesize=(W, H), invariant=1)

    def label(x, y, text, size, color=INK, bold=False, align="left"):
        c.setFillColor(HexColor(color))
        c.setFont("Helvetica-Bold" if bold else "Helvetica", size)
        draw = {"left": c.drawString, "right": c.drawRightString, "center": c.drawCentredString}
        draw[align](x, H-y, text)

    def rule(x1, y1, x2, y2, color=GRID, width=.8):
        c.setStrokeColor(HexColor(color))
        c.setLineWidth(width)
        c.line(x1, H-y1, x2, H-y2)

    def marker(x, y, color, radius=4):
        c.setFillColor(HexColor(color))
        c.circle(x, H-y, radius, stroke=0, fill=1)

    def pct(value):
        return f"{value:.1f}".replace(".", ",") + " %"

    c.setFillColor(HexColor(BG))
    c.rect(0, 0, W, H, fill=1, stroke=0)
    label(32, 48, "El intervalo del 90 % frente a los datos", 32, bold=True)
    label(33, 77, "Mínimas observadas dentro del intervalo de Ridge en la primera fecha de pronóstico", 15, MUTED)
    rule(32, 98, 948, 98)
    label(32, 131, "Red de estaciones", 19, bold=True)
    label(368, 131, "Cobertura por estación", 19, bold=True)
    rule(332, 121, 332, 438)

    # Local equirectangular projection, with north up and equal distance scale on both axes.
    def project(lon, lat):
        return (60 + (lon+71.1)*104*math.cos(math.radians(15.6)), 160 + (-14.15-lat)*104)
    for lon in [-71, -70, -69]:
        x, _ = project(lon, -15)
        rule(x, 161, x, 433)
        label(x, 452, f"{-lon}° O", 12, MUTED, align="center")
    for lat in [-15, -16]:
        _, y = project(-70, lat)
        rule(60, y, 283, y)
        label(55, y+4, f"{-lat}° S", 11.5, MUTED, align="right")
    map_labels = {"Crucero": (-9, -10, "right"), "Puno": (11, -8, "left"), "Mazocruz": (-9, -6, "right")}
    for site in sites:
        name = site["station"]
        x, y = project(float(site["longitude"]), float(site["latitude"]))
        color = AMBER if coverage[name] < 90 else ICE
        marker(x, y, color, 5)
        if name in map_labels:
            dx, dy, align = map_labels[name]
            label(x+dx, y+dy, name, 13, INK, True, align)

    def cx(value):
        return 536 + (value-65)*9.5

    for tick in [70, 80, 90, 100]:
        x = cx(tick)
        rule(x, 171, x, 432, MUTED if tick == 90 else GRID, 1.2 if tick == 90 else .7)
        label(x, 452, f"{tick} %", 12, MUTED, align="center")
    label(cx(90), 160, "90 % nominal", 12, INK, True, "center")
    for i, (name, value) in enumerate(sorted(coverage.items(), key=lambda row: row[1])):
        y = 183+i*23.7
        color = AMBER if value < 90 else ICE
        label(368, y+4.5, NAMES.get(name,name), 15, INK, name in ("Puno","Mazocruz"))
        rule(cx(90), y, cx(value), y, color, 2.6)
        marker(cx(value), y, color, 4.6)
        label(946, y+4.5, pct(value), 14, color, True, "right")
    rule(32, 465, 948, 465)
    label(32, 484, "Puno, Perú   ·   1 ene 2017 – 29 nov 2026", 12, MUTED)
    label(948, 484, "Fuente: observaciones de SENAMHI y evaluación v9.0", 12, MUTED, align="right")
    c.save()
    with pdfium.PdfDocument(buf.getvalue()) as doc:
        doc[0].render(scale=1.7).to_pil().convert("RGB").save(DOCS / "cobertura-estaciones.png", optimize=True)


if __name__ == "__main__":
    main()

