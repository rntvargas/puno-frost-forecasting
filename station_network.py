"""Build the station map from the two aggregate CSVs in the LaTeX source package."""
import csv
import math
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

HERE = Path(__file__).resolve().parent
NAMES = {"Azangaro": "Azángaro", "Yunguyo": "Tahuaco–Yunguyo", "Crucero_Alto": "Crucero Alto"}


def rows(source, filename):
    with (source / filename).open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def render(source, destination):
    locations = sorted(rows(source, "locations.csv"), key=lambda s: -float(s["latitude"]))
    ready = {s["station"]: s for s in rows(source, "availability_qc.csv") if s["horizon_days"] == "1"}
    assert {s["station"] for s in locations} == set(ready) and len(ready) == 11
    pdf = Canvas(str(destination / "station_network.pdf"), pagesize=(458, 211), invariant=1)
    ink, blue, grid, muted = "#18323D", "#096279", "#D2DDE0", "#435961"

    def label(x, y, value, size=8, color=ink, align="left", bold=False):
        pdf.setFont("Helvetica-Bold" if bold else "Helvetica", size)
        pdf.setFillColor(HexColor(color))
        draw = {"left": pdf.drawString, "center": pdf.drawCentredString, "right": pdf.drawRightString}
        draw[align](x, y, str(value))

    def line(x, y, u, v, color=grid, width=.55):
        pdf.setStrokeColor(HexColor(color))
        pdf.setLineWidth(width)
        pdf.line(x, y, u, v)

    def dot(x, y, radius):
        pdf.setFillColor(HexColor(blue))
        pdf.circle(x, y, radius, fill=1, stroke=0)

    def project(lon, lat):
        return 29 + (lon + 71.12) * 63 * math.cos(math.radians(15.6)), 19 + (lat + 16.90) * 63

    label(3, 197, "(a)   Station locations", 10, bold=True)
    label(182, 197, "(b)   Dates with a complete input history", 10, bold=True)
    for lon in (-71, -70, -69):
        x, _ = project(lon, -16)
        line(x, 19, x, 183)
        label(x, 6, f"{-lon}°W", 8, muted, "center")
    for lat in (-16.5, -16, -15.5, -15, -14.5):
        _, y = project(-70, lat)
        line(29, y, 163, y)
        label(25, y-3, f"{-lat:g}°S", 7.5, muted, "right")
    left, right = 290, 421
    for tick in (0, 25, 50, 75, 100):
        x = left + (right-left)*tick/100
        line(x, 19, x, 183)
        label(x, 6, f"{tick}%", 8, muted, "center")
    for i, station in enumerate(locations, 1):
        name = station["station"]
        x, y = project(float(station["longitude"]), float(station["latitude"]))
        dot(x, y, 6)
        label(x, y-2.35, i, 6.8, "#FFFFFF", "center", True)
        row_y = 177 - 15.1*(i-1)
        label(193, row_y-3, i, 8, muted, "right")
        label(200, row_y-3, NAMES.get(name, name), 8.7)
        data = ready[name]
        percentage = 100*int(data["history_available"])/int(data["calendar_days"])
        assert math.isclose(percentage, float(data["issue_pct"]), abs_tol=1e-8)
        end = left + (right-left)*percentage/100
        line(left, row_y, end, row_y, blue, 1.25)
        dot(end, row_y, 2.4)
        label(455, row_y-3, f"{percentage:.1f}%", 8, ink, "right")
    pdf.save()


if __name__ == "__main__":
    render(HERE / "results", HERE)

