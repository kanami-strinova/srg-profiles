"""Rebuild the vector diagram used in Section 5. Requires ReportLab."""

from itertools import combinations
from pathlib import Path

from reportlab.lib.colors import HexColor, white
from reportlab.pdfgen.canvas import Canvas

ink = HexColor("#193A52")
accent = HexColor("#AC4525")
muted = HexColor("#476880")
green = HexColor("#00695D")
c = Canvas(
    str(Path(__file__).with_name("fold.pdf")),
    pagesize=(432, 135),
    invariant=1,
    pageCompression=1,
)
c.setTitle("Parity projection with a repeated fibre")
c.setAuthor("Research draft")


def label(x, y, s, color=ink, size=9):
    c.setFillColor(color)
    c.setFont("Helvetica-Bold", size)
    c.drawCentredString(x, y, s)


def edge(a, b, col=ink, width=1):
    c.setStrokeColor(col)
    c.setLineWidth(width)
    c.line(*a, *b)


def dot(p, col, text):
    c.setFillColor(col)
    c.setStrokeColor(white)
    c.setLineWidth(1)
    c.circle(*p, 7.5, fill=1)
    label(p[0], p[1] - 3, text, white)


def clique(x):
    # Vertices 1,2,3 form the exterior triple. Vertex 4 is inside.
    pts = [(x, 18), (x + 30, 96), (x + 61, 18), (x + 30, 43)]
    for a, b in combinations(pts, 2):
        edge(a, b, ink, 1.15)
    return pts


left = clique(18)
right = clique(269)
twins = [(125, 97), (157, 29)]
for v in twins:
    for u in left[:3]:
        edge(v, u, accent, 1.1)
for group in [left, right]:
    for i, pos in enumerate(group):
        dot(pos, ink, str(i + 1))
for v, name in zip(twins, "ab"):
    dot(v, accent, name)
dot((389, 54), accent, "y")
label(87, 119, "Six vertices", green, 10)
label(336, 119, "Parity projection", green, 10)
label(389, 31, "isolated", muted, 8)
edge((181, 58), (243, 58), green, 1.45)
edge((236, 62), (243, 58), green, 1.45)
edge((236, 54), (243, 58), green, 1.45)
label(212, 70, "identify a, b", green)
label(212, 41, "cancel pairs", muted, 8)
c.showPage()
c.save()
