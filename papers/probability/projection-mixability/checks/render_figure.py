"""Render the paper's vector graphic from the table written by verify_revision.py."""
import csv
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

HERE = Path(__file__).resolve().parent
FONT_DIR = Path(reportlab.__file__).resolve().parent / "fonts"
for alias, path in [("V", "Vera.ttf"), ("VB", "VeraBd.ttf"), ("VI", "VeraIt.ttf")]:
    pdfmetrics.registerFont(TTFont(alias, str(FONT_DIR / path)))

ink, green, rust = "#173D64", "#00766E", "#B34E19"
slate, axis, grid = "#394F61", "#718395", "#D7E0E6"


def label(pdf, x, y, text, size=9, color=ink, face="V", align="l"):
    pdf.setFont(face, size)
    pdf.setFillColor(HexColor(color))
    {"l": pdf.drawString, "c": pdf.drawCentredString,
     "r": pdf.drawRightString}[align](x, y, text)


def line(pdf, x0, y0, x1, y1, color, width=0.6, dash=()):
    pdf.setLineWidth(width)
    pdf.setDash(dash)
    pdf.setStrokeColor(HexColor(color))
    pdf.line(x0, y0, x1, y1)
    pdf.setDash()


def variance():
    with (HERE / "risk_d3.csv").open(encoding="utf-8") as stream:
        data = [list(map(float, row)) for row in list(csv.reader(stream))[1:]]
    out = HERE.parent / "figures" / "variance.pdf"
    out.parent.mkdir(exist_ok=True)
    pdf = Canvas(str(out), pagesize=(440, 198), invariant=1,
                 initialFontName="V", initialFontSize=9)
    pdf.setTitle("Worst menu variance in dimension three")
    pdf.setAuthor("")
    pdf.setLineCap(1)
    def x(c):
        return 42 + (c - 1) * 150
    def y(v):
        return 31 + v * 4070
    # Use a shared mathematical axis label in both editions.
    label(pdf, 14, 185, "V", 11, slate, "VI")
    label(pdf, 22, 182.5, "k", 7.7, slate, "VI")
    for i, color, pattern in [(1, rust, (2, 2)), (2, green, (6, 2)), (3, ink, ())]:
        left = 188 + (i - 1) * 79
        line(pdf, left, 189, left + 18, 189, color, 1.8, pattern)
        label(pdf, left + 22, 186, f"k = {i}", 9, color, "VB")
    for v in [0, .01, .02, .03]:
        line(pdf, x(1), y(v), x(3.5), y(v), grid if v else axis)
        label(pdf, x(1) - 7, y(v) - 3, f"{v:.2f}" if v else "0", 8.5, slate, align="r")
    for c in [1, 1.5, 2, 2.5, 3, 3.5]:
        line(pdf, x(c), 31, x(c), 28, axis)
        label(pdf, x(c), 16, f"{c:g}", 8.5, slate, align="c")
    label(pdf, 229, 2, "c", 11, slate, "VI",align="c")
    for c in [1.5, 3]:
        line(pdf, x(c), 34, x(c), y(.034), "#9AACB8", 0.7, (3, 3))
    for i, color, stop, pattern in [(3, ink, 3.5, ()), (2, green, 3, (6, 2)), (1, rust, 1.5, (2, 2))]:
        path = pdf.beginPath()
        path.moveTo(x(data[0][0]), y(data[0][i]))
        for row in data[1:]:
            if row[0] <= stop:
                path.lineTo(x(row[0]), y(row[i]))
        pdf.setDash(pattern)
        pdf.setLineWidth(1.9)
        pdf.setStrokeColor(HexColor(color))
        pdf.drawPath(path)
        pdf.setDash()
    for a, v, color in [(1.5, 0, rust), (3, 0, green), (3, 1/60, ink)]:
        pdf.setFillColor(HexColor(color))
        pdf.circle(x(a), y(v), 2.7, stroke=0, fill=1)
    label(pdf, x(3) + 6, y(1/60) + 7, "1/60", 9, ink, "VB")
    for cutoff, color in [(1.5, rust), (3, green)]:
        label(pdf, x(cutoff), 174, f"c = {cutoff:g}", 8.5, color, "VB", align="c")
    pdf.showPage()
    pdf.save()


if __name__ == "__main__":
    variance()
