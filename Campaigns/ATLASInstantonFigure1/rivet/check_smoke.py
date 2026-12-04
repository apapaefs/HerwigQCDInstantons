"""Check both azimuthal observables and the Figure 1 selection on smoke.hepmc."""

import argparse
import math

import yoda


def check(filename):
    objects = yoda.read(filename)
    for mode, (angular_histogram, angular_value) in {
        "FOLDED": ("sigma_dphi", 0.27306931397175455),
        "PAIRNORM": ("sigma_dphi_pairnorm", 0.21905943819256235),
    }.items():
        base = f"/QCD_INSTANTON_ATLAS_FIG1:PHI={mode}:ROWS=0/"
        for counter, count in {"generated": 2, "selected": 1, "selected_with_pairs": 1}.items():
            if objects["/RAW" + base + counter].sumW() != count:
                raise ValueError(f"Unexpected {counter} count for {mode}")
        expected = {"ntrk": 4, "st": 12.4, "mean_eta": 0.42,
                    "mean_abs_deta": 0.23666666666666666, angular_histogram: angular_value}
        for name, value in expected.items():
            histogram = objects["/RAW" + base + name]
            filled = [b for b in histogram.bins() if b.sumW()]
            if (len(filled) != 1 or filled[0].sumW() != 1
                    or not filled[0].xMin() <= value < filled[0].xMax()):
                raise ValueError(f"{mode}/{name} should contain one event at {value}")
            estimate = objects[base + name]
            area = sum(v*w for v, w in zip(estimate.vals(), estimate.xWidths()))
            if not math.isclose(area, 1, rel_tol=1e-6):
                raise ValueError(f"{mode}/{name} has area {area}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("yoda_file")
    check(parser.parse_args().yoda_file)
    print("Both angular modes passed the selection, bin-content and normalization checks.")
