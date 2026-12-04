#!/usr/bin/env python3
"""Rebuild one five-panel comparison from merged Rivet histograms."""

import argparse
import csv
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET

import yoda

HERE = Path(__file__).resolve().parent
ANALYSIS = "QCD_INSTANTON_ATLAS_FIG1"
ATLAS_DATA = HERE.parent / "reference/atlas-figure1-data.tsv"
PANELS = {
    "ntrk": ("(a) Charged track multiplicity", "1"),
    "st": ("(b) Scalar sum of track transverse momenta", "2 GeV"),
    "mean_eta": ("(c) Mean track pseudorapidity", "0.125"),
    "mean_abs_deta": ("(d) Mean pairwise pseudorapidity separation", "0.0625"),
    "sigma_dphi": ("(e) Pairwise azimuthal width (candidate MC definition)", "0.025 rad"),
}
CURVES = {
    "herwig-mpi-on": ("Herwig 7.3.0, MPI on, shower veto on", "#3366FF", "-"),
    "herwig-mpi-off": ("Herwig 7.3.0, MPI off, shower veto on", "#3366FF", "--"),
    "sherpa-mpi-on": ("Sherpa 3.1.x, MPI on, default ceiling", "#EE3311", "-"),
    "sherpa-mpi-off": ("Sherpa 3.1.x, MPI off", "#EE3311", "--"),
    "herwig-veto-off": ("Herwig 7.3.0, shower veto off", "#3366FF", "--"),
    "sherpa-mpi-10": (r"Sherpa 3.1.x, $Q_{\rm MPI}=\max(1/\rho,10\,\mathrm{GeV})$", "#EE3311", "-"),
    "herwig-mpi-cr-off": ("Herwig 7.3.0, shower veto on", "#3366FF", "-"),
    "herwig-mpi-cr-veto-off": ("Herwig 7.3.0, shower veto off", "#3366FF", "--"),
    "sherpa-mpi-cr-off": ("Sherpa 3.1.x, nominal shower", "#EE3311", "-"),
}
COMPARISONS = {
    "nominal": ("Particle-level instantons, CR on",
                ["herwig-mpi-on", "herwig-mpi-off", "sherpa-mpi-on", "sherpa-mpi-off"]),
    "raised-veto-on": ("Particle-level instantons, MPI and CR on", ["herwig-mpi-on", "sherpa-mpi-10"]),
    "raised-veto-off": ("Particle-level instantons, MPI and CR on", ["herwig-veto-off", "sherpa-mpi-10"]),
    "sherpa-ceilings": ("Particle-level Sherpa instantons, MPI and CR on", ["sherpa-mpi-on", "sherpa-mpi-10"]),
    "veto-off-nominal-sherpa": ("Particle-level instantons, MPI and CR on", ["herwig-veto-off", "sherpa-mpi-on"]),
    "mpi-cr-off": ("Particle-level instantons, MPI and CR off",
                   ["herwig-mpi-cr-off", "herwig-mpi-cr-veto-off", "sherpa-mpi-cr-off"]),
}


def bin_fractions(source, dest):
    """Convert normalized densities to bin fractions; verify them against raw weighted counts."""
    objects = yoda.read(str(source))
    base = "/" + ANALYSIS
    candidate = base + "/sigma_dphi"
    if candidate in objects and objects[candidate].annotation("PhiEstimator", "") == "SignedPairSDOverSqrtPairs":
        prefix = base
        phi_name = "sigma_dphi"
    else:
        candidates = [key for key in objects if key.startswith(base + ":")
                      and "PHI=PAIRNORM" in key.split("/")[1].split(":")
                      and key.endswith("/sigma_dphi_pairnorm")]
        if len(candidates) != 1:
            raise ValueError(f"Expected one nominal PHI=PAIRNORM histogram in {source}")
        prefix, phi_name = candidates[0].rsplit("/", 1)

    estimates, peaks = [], {}
    for panel in PANELS:
        path = prefix + "/" + (phi_name if panel == "sigma_dphi" else panel)
        estimate = objects[path]
        raw = objects["/RAW" + path]
        widths = estimate.xWidths()
        if not all(math.isclose(width, widths[0]) for width in widths):
            raise ValueError(f"Unexpected bin widths for {source}, {panel}")
        estimate.scale(widths[0])
        total = raw.sumW(includeOverflows=True)
        for b, count in zip(estimate.bins(), raw.bins(), strict=True):
            if not (math.isclose(b.val(), count.sumW() / total, rel_tol=1e-5, abs_tol=1e-14)
                    and math.isclose(b.totalErrAvg(), math.sqrt(count.sumW2()) / total,
                                     rel_tol=1e-5, abs_tol=1e-14)):
                raise ValueError(f"Bin fraction or uncertainty disagrees with raw counts in {source}, {panel}")
        estimate.setPath(base + "/" + panel)
        estimates.append(estimate)
        peaks[panel] = max(b.val() + b.totalErrAvg() for b in estimate.bins())
    yoda.write(estimates, str(dest))
    return peaks


def prepare_atlas_data(mc_path, dest):
    """Use the MC bin grid for Rivet and mask every unpublished bin."""
    mc = yoda.read(str(mc_path))
    data = {}
    for name in PANELS:
        path = f"/{ANALYSIS}/{name}"
        data[name] = yoda.Estimate1D(mc[path].xEdges(), path)
        data[name].setAnnotation("Source", "ATLAS arXiv:2611.22092v1, Figure 1, digitized Data markers")
        data[name].setAnnotation("ErrorInfo", "Horizontal extent is bin width. Upper-panel statistical error lengths unresolved.")
    with ATLAS_DATA.open() as source:
        for row in csv.DictReader(source, delimiter="\t"):
            name = row["observable"]
            x, y = float(row["x"]), float(row["y"])
            b = data[name].binAt(x)
            coordinates = (float(row["x_low"]), x, float(row["x_high"]))
            if not all(math.isclose(a, v, abs_tol=1e-10)
                       for a, v in zip(coordinates, (b.xMin(), b.xMid(), b.xMax()))):
                raise ValueError(f"ATLAS bin differs from Rivet bin for {name} at {x}")
            if not math.isnan(b.val()) or not math.isfinite(y) or y < 0.:
                raise ValueError(f"Duplicate or invalid ATLAS value for {name} at {x}")
            if row["err_minus"] or row["err_plus"]:
                b.set(y, (-float(row["err_minus"]), float(row["err_plus"])), "stats")
            else:
                b.setVal(y)
    for name, estimate in data.items():
        for b in estimate.bins():
            if math.isnan(b.val()):
                estimate.maskBin(b.index())
        if len(estimate.bins()) == 0:
            raise ValueError(f"No ATLAS data for {name}")
    yoda.write(list(data.values()), str(dest))
    return {name: max(b.val() + b.totalErrAvg() for b in estimate.bins())
            for name, estimate in data.items()}


def plot_config(legend, peaks):
    config = [
        f"BEGIN PLOT /{ANALYSIS}/.*", "LogY=0", "YMin=0", "RatioPlot=0",
        "LegendTitle=" + legend, "LegendAnchor=lower left", "LegendAlign=l",
        "LegendXPos=0.00", "LegendYPos=1.10", "PlotSizeX=14", "PlotSizeY=10",
        "TopMargin=0.74", "BottomMargin=1.6", "XLabelSep=-0.10", "END PLOT",
    ]
    for name, (title, width) in PANELS.items():
        config.extend([f"BEGIN PLOT /{ANALYSIS}/{name}", "Title=" + title,
                       "YLabel=Fraction of events / " + width,
                       f"YMax={1.10 * max(curve[name] for curve in peaks):.9g}"])
        if name == "sigma_dphi":
            config.append(r"XLabel=ATLAS $\sigma(\Delta\phi)$, MC $s_{\rm pair}/\sqrt{N_{\rm pair}}$ [rad]")
        config.append("END PLOT")
    return "\n".join(config) + "\n"


def assemble(work, paths, output, env):
    """Arrange native vector panels and reuse their shared legend in the sixth cell."""
    cell_width = 291
    boxes = []
    for index, path in enumerate(paths):
        page = ET.fromstring(subprocess.check_output(["pdftotext", "-bbox", path, "-"])).find(".//{*}page")
        words = page.findall("{*}word")
        title = next(word for word in words if word.text == f"({chr(97 + index)})")
        last_legend_word = next(word for word in words if word.text == "(digitized)")
        split = (float(last_legend_word.get("yMax")) + float(title.get("yMin"))) / 2
        boxes.append((float(page.get("width")), float(page.get("height")), split))
        shutil.copyfile(path, work / f"panel{index}.pdf")
    panel_height = max(cell_width * (h - split) / w for w, h, split in boxes)
    row_height = panel_height + 7
    tex = [r"\documentclass{article}", r"\usepackage{graphicx,tikz,hyperref}",
           rf"\usepackage[paperwidth=900bp,paperheight={2 * row_height + 5:.3f}bp,margin=0pt]{{geometry}}",
           r"\pagestyle{empty}\hypersetup{hidelinks,pdftitle={Instanton Figure 1 comparison}}",
           r"\begin{document}\noindent\begin{tikzpicture}[remember picture,overlay]"]

    def place(x, y, content):
        tex.append(rf"\node[anchor=north west,inner sep=0] at ([xshift={x:.3f}bp,yshift=-{y:.3f}bp]current page.north west) {{{content}}};")

    for index, (_, _, split) in enumerate(boxes):
        place(6 + (index % 3) * 298, 3 + (index // 3) * row_height,
              rf"\includegraphics[width={cell_width}bp,trim=0bp 0bp 0bp {split:.3f}bp,clip]{{panel{index}.pdf}}")
    width, height, split = boxes[0]
    x, y = 602, 3 + row_height + .09 * panel_height
    place(x + 14, y, rf"\includegraphics[width=267bp,trim=38bp {height - split:.3f}bp 8bp 0bp,clip]{{panel0.pdf}}")
    place(x + 20, y + 267 * split / (width - 46) + 7,
          r"\parbox{245bp}{\raggedright\fontsize{10}{13}\selectfont"
          r"\(pp\) at 13 TeV, \(10<S_{\rm T}<20\) GeV.\\"
          r"\href{https://arxiv.org/abs/2611.22092}{ATLAS, arXiv:2611.22092, Fig.~1}.\\"
          r"Panel (e) uses a candidate MC estimator.}")
    tex.append(r"\end{tikzpicture}\end{document}")
    (work / "figure.tex").write_text("\n".join(tex))
    for _ in range(2):
        subprocess.run(["pdflatex", "-halt-on-error", "-interaction=nonstopmode", "figure.tex"],
                       check=True, cwd=work, env=env, stdout=subprocess.DEVNULL)
    shutil.copyfile(work / "figure.pdf", output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("comparison", choices=COMPARISONS)
    parser.add_argument("--inputs", type=Path, default=HERE / "inputs",
                        help="Directory containing the named merged YODA files")
    parser.add_argument("--output", type=Path, help="Output PDF path (default: COMPARISON.pdf)")
    args = parser.parse_args()
    output = (args.output or Path(args.comparison + ".pdf")).resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    legend, samples = COMPARISONS[args.comparison]
    with TemporaryDirectory() as directory:
        work = Path(directory)
        curves, peaks = [], []
        for key in samples:
            path = work / (key + ".yoda.gz")
            label, colour, style = CURVES[key]
            if args.comparison == "sherpa-ceilings" and key == "sherpa-mpi-10":
                style = "--"
            peaks.append(bin_fractions(args.inputs / path.name, path))
            curves.append(f"{path}:Name={key}:Title={label}:LineColor={colour}:LineStyle={style}")
        atlas = work / "data.yoda.gz"
        peaks.append(prepare_atlas_data(work / (samples[0] + ".yoda.gz"), atlas))
        curves.append(f"{atlas}:Name=atlas:Title=ATLAS minimum-bias data (digitized):"
                      "LineColor=black:ConnectBins=0:MarkerStyle=o:MarkerSize=3")
        config = work / "figure.plot"
        config.write_text(plot_config(legend, peaks))
        # Use Rivet's public dry-run CLI and execute its five native panel scripts serially.
        # The temporary gallery keeps outputs from unrelated jobs intact.
        env = os.environ.copy()
        tex_config = env.get("TEXMFCNF", "")
        if os.pathsep not in tex_config and Path(tex_config).is_absolute() and not Path(tex_config).exists():
            # Some Rivet activation scripts refer to an optional bundled TeX tree.
            for variable in ("TEXMFCNF", "TEXMFHOME", "TEXINPUTS"):
                env.pop(variable, None)
        plugin = str(HERE.parent / "rivet")
        for key in ("RIVET_PLOT_PATH", "RIVET_INFO_PATH"):
            env[key] = os.pathsep.join(filter(None, (plugin, env.get(key))))
        gallery = work / "gallery"
        subprocess.run(["rivet-mkhtml", "--dry-run", "--offline", "--single", "-c", config, "-o",
                        gallery, "-t", legend, *curves], check=True, env=env, cwd=work)
        paths = []
        for panel in PANELS:
            script = gallery / ANALYSIS / (panel + ".py")
            subprocess.run([sys.executable, script], cwd=script.parent, env=env, check=True)
            paths.append(script.with_suffix(".pdf"))
        assemble(work, paths, output, env)
    print(output)


if __name__ == "__main__":
    main()
