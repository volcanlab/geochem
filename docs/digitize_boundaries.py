"""Measurements used for the approximate boundaries of geochem, and their check.

The articles that proposed these diagrams have the boundaries only as drawings. The
positions of the lines were measured on figures of other publications, and are listed
here in pixels of the image (or points of the PDF page), with the position of the axis
ticks. No coordinates of other programs or spreadsheets are used. The figures are not
included: see THIRD_PARTY.md for the references and licenses.

Coordinate frames recovered from the traces and axis calibration (x right, y down):

- Altermann 3A, 2A and 2B: scanned page panels in pixels. The axis reference
  spans in x by y are about 1120 x 1110, 1164 x 836 and 1173 x 870 pixels,
  respectively. The 3A conversion corrects the tilt before log interpolation;
  2A and 2B use affine calibration with log x and linear SiO2.
- Rollinson 3.10: page scan in pixels. Reference axes span about 951 x 638
  pixels in the sampled region, using affine calibration and the R1 tick spacing.
- Kraus 18, Jing 11a and Li 8A: panel image coordinates in pixels. The recorded
  tick spans are 533.25 x 345.25, 564 x 454 and 1077 x 750 pixels, respectively.
  Kraus uses log x and linear y; Jing and Li use linear x and y.
- Dusel-Bacon B4 and Bylina 10B: uncropped PDF page coordinates in points,
  not raster pixels. Tick spans are 71.55 x 58 and 178.111 x 137.140 points,
  respectively. Dusel-Bacon uses two log axes; Bylina uses log x and linear y.

These spans describe the calibration, not the full image. Full raster sizes,
export DPI, and exact crop bounds or offsets were not recorded in these notes
and cannot be recovered from axis ticks alone. See convert() for the anchors.

Run it from the repository to convert the measurements to the units of the diagrams and
report the distance from each measured trace to the corresponding package boundary:

    python docs/digitize_boundaries.py
"""

import numpy as np

from geochem.plt.adakite import ADAKITE_FIELDS
from geochem.plt.delaroche import R1R2_GRANITE_LINE, R1R2_LINES
from geochem.plt.winchester_floyd import WINCHESTER_FLOYD_LINES

# Measured lines, as (x, y) of the image, with y downwards
PIXELS = {
    # Altermann (1991), figs. 3A, 2A and 2B, on the scanned pages
    "altermann_3A": [
        [(390, 977.5), (490, 973), (560, 969), (602.8, 966.4), (626, 950), (645, 918),
         (659.4, 892.6), (691, 850.8), (712.6, 824.6), (736.5, 802.7), (760, 782),
         (806.9, 751.5), (850.3, 728.7), (885.1, 713.2), (905, 710.5), (935.1, 712.5),
         (956.6, 722.2)],
        [(430, 834.5), (520, 830), (610, 824.5), (645.9, 818.4), (690.1, 809.2),
         (725, 797), (759.5, 782.6)],
        [(420.3, 616), (559.7, 657.1), (706.1, 699.5), (724, 701.5), (760.1, 699.5),
         (799.9, 691.7)],
        [(621.1, 451.5), (669.9, 466.2), (780.1, 499.8), (808.1, 507.7)],
        [(741.6, 241.3), (800, 331), (861, 428.7), (901.1, 485.9), (1000.2, 545.7),
         (1100.3, 605.5)],
        [(810, 1150), (808, 850), (805.5, 575), (809.5, 510.9), (835, 470), (862, 428)],
    ],
    "altermann_2A": [
        [(251, 620.5), (450, 619), (640, 616.5), (707, 618.2), (820.8, 665),
         (969, 728)],
        [(417, 379), (530, 378.5), (630, 377.5), (662, 379.5), (690.2, 381.5),
         (735.2, 387.8), (755.1, 392.7), (785, 404), (819.6, 416), (850, 432),
         (889.3, 455.5)],
        [(888.9, 455.4), (944.9, 450.5), (1041.9, 439)],
        [(638.2, 618.2), (679.5, 581.4), (715.2, 556.3), (749.6, 533.3), (818, 495),
         (888.5, 455)],
        [(511, 136), (780, 134), (1055, 131)],
        [(734.6, 388.5), (799.1, 336.9), (852.8, 294.8), (960.3, 208.3),
         (1054.3, 131.1), (1114, 83)],
        [(853, 294), (1000, 295), (1136, 294.5)],
        [(574, 618), (660, 494), (734.3, 388.5)],
        [(509.9, 727.9), (597.4, 617.5)],
        [(492.4, 833.4), (599.8, 724.8), (706.5, 617.5)],
    ],
    "altermann_2B": [
        [(328, 627.5), (700, 628), (1093, 628.5)],
        [(337, 374.5), (500, 377), (720, 379.5), (789.9, 387), (860.8, 394.6),
         (930.5, 425), (1007, 459), (1032, 470), (1059.5, 492.5), (1101.1, 530.8),
         (1130.5, 555.4)],
        [(486, 124), (700, 124.5), (876.4, 127), (920.9, 81.9)],
        [(860.5, 815), (860.5, 600), (860.5, 394), (868.9, 296.1), (874.5, 124.9)],
        [(867, 296), (983, 296)],
        [(1007, 459.5), (1126, 460.5)],
    ],
    # Dusel-Bacon et al. (2007), fig. B4: vector drawing, coordinates of the PDF page
    "dusel_bacon": [
        [(257.06, 218.03), (233.15, 205.76), (211.27, 213)],
        [(105.62, 183.08), (190.45, 206.26), (210.64, 203.9)],
        [(137.48, 224.16), (202.47, 219.25)],
        [(111.75, 247.45), (175.52, 243.78), (202.49, 219.25), (211.07, 212.62)],
        [(173.06, 166.52), (211.07, 175.11)],
        [(257.06, 251.74), (256.78, 217.93), (276.06, 193.5)],
        [(222.11, 164.69), (211.08, 174.77), (211.07, 275.04)],
        [(190.23, 122.38), (222.11, 164.69), (230.08, 172.04), (276.06, 193.5),
         (295.07, 193.5)],
        [(229.89, 172.01), (243.57, 107.05)],
        [(238.68, 73.95), (246.63, 127.29), (255.83, 140.16), (280.35, 156.1),
         (295.07, 163.46)],
    ],
    # Bylina (2006), fig. 10B: vector drawing, coordinates of the PDF page
    "bylina": [
        [(448.18, 494.12), (392.89, 552.35), (374.53, 583.24)],
        [(366.08, 514.63), (428.28, 514.63)],
        [(406.28, 538.64), (460.17, 538.64)],
        [(355.33, 548.94), (385.21, 548.94), (392.89, 552.35), (400.7, 555.83),
         (410.62, 559.24), (486.19, 552.35)],
        [(335.88, 583.24), (387.92, 583.24), (419.06, 596.95)],
        [(410.62, 559.24), (387.92, 572.95), (381.26, 583.24)],
        [(366.08, 610.66), (387.92, 583.24)],
        [(364.54, 602.06), (376.85, 583.24)],
    ],
    # Kraus et al. (2013), fig. 18
    "kraus": [
        [(128, 244), (300, 244.1), (550, 245.4)],
        [(182, 145.5), (300, 145.1), (406.5, 145.4), (440, 161), (476.1, 176.9),
         (515, 205), (539, 226.5), (549.8, 246.5), (593.5, 267)],
        [(242, 47), (415.5, 48.5)],
        [(415.3, 48.2), (447.5, 21.5), (472, 8)],
        [(407, 350), (407, 200), (406.5, 145.5), (410.1, 114), (413.8, 48.4)],
        [(410.5, 113.5), (618, 114)],
        [(476, 177), (621, 178.5)],
        [(460, 349.5), (511.8, 321.1), (520, 312.5), (529, 292), (550.7, 245.6)],
    ],
    # Jing et al. (2026), fig. 11a
    "jing": [
        [(100.2, 137.9), (104.2, 192), (108.2, 240.1), (112.6, 300), (129.3, 336.1),
         (151.3, 372), (183.8, 396), (210.6, 410.1), (210.6, 431.9), (210.6, 450.1),
         (210.6, 457.3)],
        [(79.2, 137.9), (79.2, 162), (79.2, 383.6), (90.7, 431.9), (104.2, 443.9),
         (122.7, 457.3), (210.6, 457.3)],
        [(79.2, 137.9), (100.2, 137.9)],
        [(148.9, 412), (148.9, 430), (149, 450)],
        [(160, 404.5), (200, 410.9), (250, 418), (300, 425.5), (350, 434),
         (397.9, 443.9)],
        [(400.5, 446), (401, 450), (400.3, 454)],
        [(148.5, 457.3), (399.9, 457.3)],
    ],
    # Li et al. (2023), fig. 8A
    "li": [
        [(192.8, 100.6), (213.9, 140.6), (240, 190), (261.6, 240.2), (283.4, 290.2),
         (306.3, 346.3), (328.2, 403.7), (357, 478), (381.9, 556.3), (399.1, 612.3),
         (418.8, 670.4), (429, 712.2), (435, 745.1), (437.1, 783.3), (434.9, 813.3),
         (429.1, 843.5), (408.3, 876.7), (388.3, 894.7), (371.6, 905.2), (348.3, 912),
         (311.6, 913.1), (282, 905.6), (255, 898.7), (221.7, 885.3), (198.5, 870.5),
         (185.6, 859.4), (169.9, 839.9), (156.5, 811.9), (146, 790.4), (140.5, 766.6),
         (138.8, 740), (133.5, 610), (129.2, 540), (128.3, 440), (128.3, 330),
         (131.8, 200), (134, 100), (192.8, 100.6)],
        [(383.9, 883.4), (388.8, 859.8), (395.3, 837.7), (419.7, 814.7), (437.7, 809.3),
         (560.3, 817.9), (699.8, 835.3), (849.8, 854.5), (1000.2, 875), (1193, 903.8),
         (1190, 953), (750, 953), (451.6, 940.3), (406.4, 931.2), (392.2, 914.2),
         (383.9, 883.4)],
    ],
    # Rollinson (1993), fig. 3.10 (p. 62)
    "rollinson": [
        [(489.5, 1739.2), (727.2, 1740.3), (893.3, 1740.9), (1391.3, 1754.9)],
        [(727.2, 1740.3), (749.2, 1667.8), (800.3, 1521.9)],
        [(893.3, 1740.9), (899, 1716.9), (907.2, 1693.3), (927.1, 1659.2),
         (936.2, 1647.4), (970.4, 1610.8), (1012.2, 1580.1), (1056.1, 1557),
         (1104.1, 1538.2), (1180.5, 1517.4), (1232, 1507.8), (1285.1, 1501.2)],
        [(478.4, 1732.2), (525, 1652.8), (567.3, 1588.3), (614.5, 1527.1),
         (644.2, 1498.3)],
        [(433.5, 1551.4), (512.5, 1485.3), (533.1, 1467.8), (653.9, 1356.4),
         (739, 1271.5), (877, 1128.3)],
        [(475, 1449.7), (533.1, 1467.8), (644.2, 1498.3), (687, 1507.9),
         (752.1, 1517.9), (800.3, 1521.9), (878, 1522.1), (918.1, 1515.9),
         (966.1, 1509), (1014.5, 1494.9), (1134.9, 1449.9), (1228.7, 1404.2)],
        [(580.2, 1317.4), (653.9, 1356.4), (744.1, 1391.3), (795, 1404),
         (875.2, 1414.1), (943.4, 1408.1), (973.7, 1400.5), (1016.4, 1389.5),
         (1099, 1359.1), (1191.5, 1313.1)],
        [(661.5, 1218.9), (739, 1271.5), (783.9, 1292.8), (828.1, 1307.4),
         (898.2, 1316.9), (958.3, 1315.1), (980.6, 1309.8), (1020.5, 1301.3),
         (1082.8, 1279.5), (1187.3, 1230)],
        [(853.1, 1111.5), (877, 1128.3), (897.2, 1138.3), (920.8, 1148.6),
         (946.9, 1157.1), (995.5, 1161.7), (1045.2, 1160.9), (1083.6, 1155.6)],
        [(967.5, 1136.2), (946.9, 1157.1), (906, 1198.5), (857.9, 1257.6),
         (828.1, 1307.4), (801.9, 1371.9), (795, 1404), (790.3, 1436.9),
         (791.6, 1486.9), (797.4, 1512.9), (800.3, 1521.9), (804.8, 1537.2),
         (832.7, 1580.3), (860.6, 1607.1), (892.3, 1628.5), (936.2, 1647.4),
         (964.2, 1654.8), (1026.7, 1666.2), (1167.9, 1681.7), (1298.1, 1689.1),
         (1389.8, 1691.7)],
        [(898.2, 1316.9), (886.1, 1337.5), (874.3, 1398.5), (875.2, 1414.1),
         (877.4, 1435.9), (884.2, 1462.8), (908.7, 1508.3), (918.1, 1515.9),
         (935.8, 1534.2), (956.7, 1550.1), (989.5, 1570.2), (1012.2, 1580.1),
         (1059.6, 1597), (1098.5, 1605.9), (1242.1, 1625), (1385.3, 1637.9)],
        [(973.7, 1400.5), (977.8, 1427.4), (986.9, 1451.7), (992.1, 1465.9),
         (1014.5, 1494.9)],
        [(980.6, 1309.8), (1000.5, 1263.9), (1019.5, 1231.6), (1047.6, 1193),
         (1083.6, 1155.6)],
        [(1047.6, 1193), (1042.1, 1217.5), (1045.4, 1243.8), (1051.5, 1257.5),
         (1061.5, 1267.6), (1082.8, 1279.5)],
        [(970.4, 1610.8), (1004.2, 1627.6), (1078.3, 1642.5), (1196.2, 1654),
         (1389.3, 1666.4)],
    ],
}


def axis(ticks, values, log=False):
    """Function that converts pixels to values, from the position of the ticks."""
    order = np.argsort(ticks)
    ticks = np.asarray(ticks, dtype=float)[order]
    values = np.asarray(values, dtype=float)[order]
    values = np.log10(values) if log else values

    def convert(pixels):
        # Linear between ticks, and with the slope of the whole axis outside them
        slope = (values[-1] - values[0]) / (ticks[-1] - ticks[0])
        inside = np.clip(pixels, ticks[0], ticks[-1])
        result = np.interp(inside, ticks, values) + (pixels - inside) * slope
        return 10 ** result if log else result
    return convert


def convert_affine(points, origin, x_end, y_end):
    """Fractions of the two axes, for a page that is slightly rotated in the scan."""
    matrix = np.array([np.subtract(x_end, origin), np.subtract(y_end, origin)]).T
    return np.linalg.solve(matrix, (np.asarray(points) - origin).T).T


def convert(name, points):
    """Values of the axes (x, y) for the points measured in one figure."""
    points = np.array(points, dtype=float)
    x, y = points.T
    if name == "altermann_3A":
        # The axes are inclined: 6 pixels in the height and 4 in the width
        x, y = x + 6 * (1223 - y) / 1110, y + 4 * (x - 133) / 1120
        return np.column_stack([
            axis([133, 507, 879, 1253], [0.01, 0.1, 1, 10], log=True)(x),
            axis([113, 486, 857, 1223], [1, 0.1, 0.01, 0.001], log=True)(y)])
    if name == "altermann_2A":
        u, v = convert_affine(points, (127, 930), (1291, 930), (126, 94)).T
        return np.column_stack([10 ** (-3 + 3 * u), 40 + 35 * v])
    if name == "altermann_2B":
        u, v = convert_affine(points, (145, 955), (1318, 958), (144, 85)).T
        return np.column_stack([10 ** (-2 + 3 * u), 40 + 35 * v])
    if name == "rollinson":
        u, v = convert_affine(points, (438.5, 1794.5), (1389, 1789), (423, 1156.3)).T
        r1 = axis([0, 0.333185, 0.661227, 1], [0, 1000, 2000, 3000])(u)
        return np.column_stack([r1, 2000 * v])
    x_axis, y_axis = {
        "dusel_bacon": (axis([103.14, 174.69], [0.02, 0.2], log=True),
                        axis([212.63, 270.63], [0.02, 0.002], log=True)),
        "bylina": (axis([321.562, 499.673], [0.001, 10], log=True),
                   axis([490.621, 627.761], [80, 40])),
        "kraus": (axis([82.25, 615.5], [0.01, 10], log=True),
                  axis([27, 372.25], [75, 40])),
        "jing": (axis([76, 640], [0, 35]), axis([9, 463], [200, 0])),
        "li": (axis([116, 1193], [0, 50]), axis([207, 957], [400, 0])),
    }[name]
    return np.column_stack([x_axis(x), y_axis(y)])


# Constants in their module order, and distance units: log10(ratio) or value / unit.
CHECKS = {
    "Zr/TiO2-Nb/Y": (WINCHESTER_FLOYD_LINES["Zr/TiO2-Nb/Y"], ("log", "log")),
    "SiO2-Nb/Y": (WINCHESTER_FLOYD_LINES["SiO2-Nb/Y"], ("log", 20)),
    "SiO2-Zr/TiO2": (WINCHESTER_FLOYD_LINES["SiO2-Zr/TiO2"], ("log", 20)),
    "(La/Yb)N-YbN": (tuple(ADAKITE_FIELDS["(La/Yb)N-YbN"].values()), (0.1, 1)),
    "Sr/Y-Y": (tuple(ADAKITE_FIELDS["Sr/Y-Y"].values()), (0.1, 1)),
    "R1-R2": ((*R1R2_LINES, R1R2_GRANITE_LINE), (1, 1)),
}

# For each source trace in PIXELS order, the corresponding 1-based package
# boundary number. The plotting modules describe what each boundary separates.
# Traces from alternate renditions can disagree at bends or extend past the
# plotted line; keeping them separate exposes these differences. In particular,
# Kraus trace 5 reaches lower SiO2 than the published package boundary.
MATCHES = {
    "altermann_3A": ("Zr/TiO2-Nb/Y", (1, 2, 3, 4, 6, 5)),
    "dusel_bacon": ("Zr/TiO2-Nb/Y", (1, 3, 2, 1, 4, 9, 5, 6, 7, 8)),
    "altermann_2B": ("SiO2-Nb/Y", (1, 2, 3, 4, 5, 6)),
    "kraus": ("SiO2-Nb/Y", (1, 2, 3, 3, 4, 5, 6, 7)),
    "altermann_2A": ("SiO2-Zr/TiO2", (1, 2, 7, 7, 3, 5, 6, 4, 8, 9)),
    "bylina": ("SiO2-Zr/TiO2", (5, 3, 6, 2, 1, 7, 9, 8)),
    "jing": ("(La/Yb)N-YbN", (1, 1, 1, 2, 2, 2, 2)),  # adakite, arc
    "li": ("Sr/Y-Y", (1, 2)),  # adakite, arc
    "rollinson": ("R1-R2", tuple(range(1, 16))),  # last trace: plutonic only
}

# A few source traces meet or cross package boundary junctions. Split their
# measured vertices at the junction instead of testing against unrelated lines.
# Keys: (source, 1-based trace). Values: (package boundary, zero-based slice).
SPLIT_MATCHES = {
    ("dusel_bacon", 6): ((9, slice(None, 2)), (1, slice(1, None))),
    ("dusel_bacon", 10): ((7, slice(0, 1)), (8, slice(1, None))),
    ("bylina", 1): ((5, slice(None, 2)), (4, slice(1, None))),
    ("bylina", 4): ((2, slice(None, 5)), (7, slice(4, None))),
}


def scale(points, units):
    """Coordinates in the units of the distances."""
    columns = [np.log10(column) if unit == "log" else column / unit
               for column, unit in zip(np.array(points, dtype=float).T, units)]
    return np.column_stack(columns)


def distance(point, line):
    """Distance from a point to a line with several segments."""
    start, step = line[:-1], np.diff(line, axis=0)
    length = np.maximum((step ** 2).sum(axis=1), 1e-12)
    t = np.clip(((point - start) * step).sum(axis=1) / length, 0, 1)
    return np.hypot(*(start + t[:, None] * step - point).T).min()


if __name__ == "__main__":
    np.set_printoptions(suppress=True, precision=4)
    for name, lines in PIXELS.items():
        print(f"\n{name}")
        for line in lines:
            values = convert(name, line)
            print("  ", ", ".join(f"({x:.4g}, {y:.4g})" for x, y in values))
    print("\nMaximum distance from traced vertices to their matched package boundary")
    for source, lines in PIXELS.items():
        kind, matches = MATCHES[source]
        constants, units = CHECKS[kind]
        print(f"  {source} / {kind} (units: {units}):")
        if len(lines) != len(matches):
            raise ValueError(f"Missing trace correspondence for {source}")
        for trace, (vertices, match) in enumerate(zip(lines, matches), 1):
            measured = scale(convert(source, vertices), units)
            parts = SPLIT_MATCHES.get((source, trace), ((match, slice(None)),))
            for number, portion in parts:
                boundary = scale(constants[number - 1], units)
                worst = max(distance(point, boundary) for point in measured[portion])
                print(f"    trace {trace:2} -> boundary {number:2}: {worst:.3f}")
