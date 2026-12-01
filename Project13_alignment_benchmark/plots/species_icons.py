"""Small vector portraits for the six species in the real-data panel."""

from matplotlib.offsetbox import DrawingArea
from matplotlib.patches import Ellipse, PathPatch
from matplotlib.path import Path


PALETTES = {
    "nomascus_leucogenys": ("#364253", "#697383", "#F7E5C8"),
    "pongo_abelii": ("#B85930", "#F2AE73", "#F7CE9E"),
    "gorilla_gorilla": ("#3F4650", "#8A9699", "#C3C9C4"),
    "homo_sapiens": ("#564252", "#E8AD8D", "#F4CCAA"),
    "pan_troglodytes": ("#463B3E", "#E1AB7D", "#F0CAA0"),
    "pan_paniscus": ("#42384A", "#96717D", "#C4898C"),
}


def portrait(species):
    """Return a portrait in a 22-point vector drawing area."""
    fur, face, accent = PALETTES[species]
    icon = DrawingArea(22, 22)
    ink = "#283039"

    def oval(x, y, width, height, color):
        icon.add_artist(Ellipse((x, y), width, height, facecolor=color, edgecolor="none"))

    def curve(points, *, fill="none", stroke="none", width=0.7):
        path = Path(points, [Path.MOVETO] + [Path.CURVE4] * (len(points) - 1))
        icon.add_artist(PathPatch(path, facecolor=fill, edgecolor=stroke, lw=width, capstyle="round"))

    human = species == "homo_sapiens"
    chimp = species == "pan_troglodytes"
    orangutan = species == "pongo_abelii"
    gibbon = species == "nomascus_leucogenys"
    gorilla = species == "gorilla_gorilla"
    bonobo = species == "pan_paniscus"
    if orangutan or gorilla:
        # The wider head covers ears at the default positions.
        for x in (2.6, 19.4):
            oval(x, 10.5, 4.0, 4.4, fur)
            oval(x, 10.5, 2.2, 2.8, face)
    else:
        for x in (3.6, 18.4):
            oval(x, 10.5, 6.0 if chimp else 3.5, 6.3 if chimp else 4.5, face if human else fur)
            if chimp:
                oval(x, 10.5, 3.5, 4.0, face)
    if human:
        oval(11, 11.0, 15.4, 18.3, face)
        curve([(3.8, 15.1), (2.7, 20.1), (8.4, 22.3), (12.6, 21.2),
               (16.8, 20.4), (18.9, 17.3), (18.0, 14.1),
               (13.8, 14.2), (10.4, 15.7), (7.5, 17.6),
               (6.5, 16.4), (5.5, 15.3), (3.8, 15.1)], fill=fur)
    else:
        oval(11, 11.5, 18 if orangutan or gorilla else 15.8, 20, fur)
        oval(11, 10.3, 12.2 if bonobo else 13.4, 14.0, face)
    if gibbon:
        for x in (6.5, 15.5):
            oval(x, 9.4, 4.5, 8.4, accent)
    if orangutan:
        for x in (6.2, 15.8):
            oval(x, 10.2, 5.1, 8.4, accent)
        curve([(6.7, 18.2), (8.7, 18.8), (9.2, 21.9), (14.3, 21.3),
               (11.7, 20.7), (15.0, 19.0), (15.7, 18.0)], fill=fur)
    if gorilla:
        curve([(5.1, 14.2), (8.1, 17.0), (13.9, 17.0), (16.9, 14.2)], stroke=fur, width=2)
    if bonobo:
        curve([(4.5, 15.1), (7.1, 15.3), (9.8, 17.6), (11.1, 19.0),
               (12.8, 17.0), (15.3, 15.3), (17.5, 15.0)], stroke=fur, width=1.8)
    if not human:
        oval(11, 7.6, 9.0 if gorilla else 7.7, 5.9, accent)
    for x in (8.1, 13.9):
        oval(x, 12.1, 1.65, 2.15, ink)
        oval(x - 0.20, 12.5, 0.56, 0.56, "#FFFFFF")
    oval(11, 8.8, 3.5 if gorilla else 1.9, 1.25, ink)
    curve([(8.8, 6.9), (9.8, 5.5), (12.2, 5.5), (13.2, 6.9)], stroke=ink)
    return icon
