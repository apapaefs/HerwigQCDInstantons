"""Extract the upper-panel black ATLAS data markers in arXiv:2611.22092v1, Figure 1."""
import argparse
import csv
import hashlib
from pathlib import Path
from statistics import linear_regression

from pypdf import PdfReader
from pypdf.generic import ContentStream


# Values printed at the major ticks in the publication, in ascending order.
# Each histogram's lower x limit and bin width define its physical bin grid.
PANELS = {
    "ntrk": (range(5, 26, 5), [i/20 for i in range(1, 7)], 3, 1, 23),
    "st": (range(10, 21), [i/5 for i in range(6)], 10, 2, 5),
    "mean_eta": ([i/2 for i in range(-5, 6)], [i/50 for i in range(1, 10)], -2.5, 0.125, 34),
    "mean_abs_deta": ([i/2 for i in range(6)], [i/50 for i in range(1, 8)], 0, 0.0625, 38),
    "sigma_dphi": ([i/20 for i in range(11)], [i/20 for i in range(1, 8)], 0, 0.025, 19),
}
PAPER_SHA256 = "55f313622587c2fae7418d6cfbebcd1ee383db73cc210501f7a8d4e5de0b862b"


def strokes(operations):
    """Read individually stroked straight segments from a PDF form."""
    for (a, move), (b, line), (_, draw) in zip(operations, operations[1:], operations[2:]):
        if (move, line, draw) == (b"m", b"l", b"S"):
            yield (*map(float, a), *map(float, b))


def tick_calibration(ticks, labels):
    # Minor ticks are shorter. ROOT sometimes draws an endpoint twice.
    longest = max(length for _, length in ticks)
    positions = sorted({v for v, length in ticks if abs(length-longest) < 0.002})
    if len(positions) != len(labels):
        raise ValueError(f"Expected {len(labels)} labelled ticks, found {positions}")
    slope, intercept = linear_regression(positions, labels)
    if max(abs((slope * v + intercept - label)/slope)
           for v, label in zip(positions, labels)) > 0.002:
        raise ValueError("Tick positions fail the linear-axis calibration")
    return lambda value: slope * value + intercept


def upper_data(operations, name):
    xlabels, ylabels, x_min, width, expected = PANELS[name]
    # The first stroked rectangle outlines the main plot. The first coloured
    # stroke starts the model curves after the black axes and tick marks.
    rect = next(a for i, (a, op) in enumerate(operations[:-1])
                if op == b"re" and operations[i+1][1] == b"S")
    left, bottom, plot_width, plot_height = map(float, rect)
    first_curve = next(i for i, (a, op) in enumerate(operations)
                       if op == b"RG" and len(set(a)) > 1)
    xticks, yticks = [], []
    for x0, y0, x1, y1 in strokes(operations[:first_curve]):
        if x0 == x1 and abs(y1-bottom) < 0.002 and 0 < y0-y1 < 0.05*plot_height:
            xticks.append((x0, y0-y1))
        if y0 == y1 and abs(x1-left) < 0.002 and 0 < x0-x1 < 0.05*plot_width:
            yticks.append((y0, x0-x1))
    to_x = tick_calibration(xticks, xlabels)
    to_y = tick_calibration(yticks, ylabels)

    # ROOT draws each measurement with a filled black circle of two Bezier
    # arcs. Legend symbols and the ratio pad come after the ATLAS legend text.
    legend = next(i for i, (a, op) in enumerate(operations)
                  if op == b"Tj" and str(a[0]) == "ATLAS")
    fills = [i for i, (_, op) in enumerate(operations[:legend]) if op == b"f"]
    if len(fills) != expected:
        raise ValueError(f"{name}: expected {expected} markers, found {len(fills)}")
    result = []
    last_fill = max(i for i, (_, op) in enumerate(operations[:fills[0]]) if op == b"RG")
    for i in fills:
        if [op for _, op in operations[i-4:i+1]] != [b"m", b"c", b"c", b"h", b"f"]:
            raise ValueError(f"{name}: unexpected marker geometry")
        colour = next(a for a, op in reversed(operations[:i]) if op == b"rg")
        if list(colour) != [0, 0, 0]:
            raise ValueError(f"{name}: marker is not black")
        start, right, end = (operations[i-4][0], operations[i-3][0], operations[i-2][0])
        if not (list(start) == list(end[4:]) and start[1] == right[5]):
            raise ValueError(f"{name}: noncircular marker")
        cx, cy = (float(start[0])+float(right[4]))/2, float(start[1])
        segments = list(strokes(operations[last_fill:i-4]))
        if len(segments) != 2 or any(abs(a[1]-cy) > 0.002 or abs(a[3]-cy) > 0.002 for a in segments):
            raise ValueError(f"{name}: inspect unexpected or vertical data error stems")
        lower, upper = sorted([segments[0][0], segments[1][2]])
        if abs((upper+lower)/2-cx) > 0.002:
            raise ValueError(f"{name}: marker disagrees with its horizontal bin extents")
        # Snap only coordinates consistent with the published uniform bin grid.
        lo = x_min + round((to_x(lower)-x_min)/width) * width
        hi = lo + width
        center = (hi+lo)/2
        if max(abs(to_x(a)-b) for a, b in [(lower, lo), (upper, hi), (cx, center)]) > 0.00015*width:
            raise ValueError(f"{name}: unexpected physical bin boundaries")
        result.append([name, f"{lo:.8g}", f"{hi:.8g}", f"{center:.8g}", f"{to_y(cy):.8g}", "", ""])
        last_fill = i+1
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paper", type=Path)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("atlas-figure1-data.tsv"))
    args = parser.parse_args()
    if hashlib.sha256(args.paper.read_bytes()).hexdigest() != PAPER_SHA256:
        raise ValueError("The PDF differs from the digitized arXiv v1 document")
    reader = PdfReader(args.paper)
    page = reader.pages[3]
    forms = [a[0] for a, op in page.get_contents().operations if op == b"Do"]
    if len(forms) != len(PANELS):
        raise ValueError("Expected five vector forms on page four")
    rows = []
    for name, form_name in zip(PANELS, forms):
        form = page["/Resources"]["/XObject"][form_name]
        rows.extend(upper_data(ContentStream(form, reader).operations, name))
    with args.output.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("observable", "x_low", "x_high", "x", "y", "err_minus", "err_plus"))
        writer.writerows(rows)
    print(f"{len(rows)} measured markers in {args.output}")


if __name__ == "__main__":
    main()
