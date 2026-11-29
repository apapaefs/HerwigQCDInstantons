"""Calculate the three-flavour size-integral scan, its peaks and numerical checks."""
import argparse
import csv
from dataclasses import replace
from math import pi
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
from scipy.optimize import minimize_scalar

from size_integral import Domain, SizeIntegral


FREEZES = (0., 0.7, 1., 1.45)  # zero selects unrestricted one-loop running above its pole
MASSES = np.unique(np.r_[np.arange(1., 6.01, 0.25), np.arange(6.5, 12.1, 0.5),
                         10.7, np.arange(13., 20.1)])
MODELS = ("undamped", "damped")
OUT = Path(__file__).resolve().parent / "lattice_damping"


def write_csv(path, rows):
    with NamedTemporaryFile(mode="w", encoding="utf-8", newline="",
                            dir=path.parent, delete=False) as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    Path(f.name).replace(path)


def record(mass, freeze, model, result):
    return dict(mass_GeV=mass, freeze_GeV=freeze, model=model, sigma_mb=result.sigma_mb,
                mean_radius_fm=result.mean_rho_fm, mean_alpha=result.mean_alpha,
                r0=result.r0, curvature=result.curvature)


def refine_peak(freeze, model_index, masses, values, **kwargs):
    i = int(np.argmax(values))
    if i in (0, len(masses)-1):
        mass = float(masses[i])
        location = "scan_boundary"
    else:
        def negative_rate(mass):
            return -SizeIntegral(mass, freeze, **kwargs).rates()[model_index].sigma_mb

        optimum = minimize_scalar(negative_rate, bounds=(masses[i-1], masses[i+1]),
                                  method="bounded", options={"xatol": 2.e-4})
        if not optimum.success:
            raise RuntimeError(optimum.message)
        mass = float(optimum.x)
        location = "interior"
    rate = SizeIntegral(mass, freeze, **kwargs).rates()[model_index]
    return dict(**record(mass, freeze, MODELS[model_index], rate), location=location)


def scan(out):
    rows, peaks = [], []
    for freeze in FREEZES:
        results = [SizeIntegral(mass, freeze).rates() for mass in MASSES]
        for mass, pair in zip(MASSES, results):
            rows.extend(record(mass, freeze, name, rate) for name, rate in zip(MODELS, pair))
        for i in range(2):
            peaks.append(refine_peak(freeze, i, MASSES, [p[i].sigma_mb for p in results]))
        print(f"Completed scan for freeze = {freeze:g} GeV", flush=True)
    write_csv(out/"rates.csv", rows)
    write_csv(out/"peaks.csv", peaks)
    plot(out, rows, peaks)


def plot(out, rows, peaks):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import LogLocator, NullLocator

    styles = [("#232d39", "-"), ("#1a7690", "--"), ("#a34426", "-."), ("#68538d", ":")]
    labels = ["One-loop running"] + [f"Freeze at {f:g} GeV" for f in FREEZES[1:]]
    with plt.rc_context({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False}):
        fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.9), sharex=True)
        fig.subplots_adjust(left=.092, right=.985, bottom=.17, top=.75, wspace=.24)
        fig.suptitle("Three-flavour gluon-fusion instanton cross section", fontsize=16, y=.985)
        for ax, model, title in zip(axes, MODELS, ("Original size measure", "With lattice-motivated damping")):
            for freeze, (colour, style) in zip(FREEZES, styles):
                sel = [r for r in rows if r["freeze_GeV"] == freeze and r["model"] == model]
                ax.plot([r["mass_GeV"] for r in sel], [r["sigma_mb"] for r in sel],
                        color=colour, ls=style, lw=2.15)
                peak = next(p for p in peaks if p["freeze_GeV"] == freeze and p["model"] == model)
                if peak["location"] == "interior":
                    ax.plot(peak["mass_GeV"], peak["sigma_mb"], "o", ms=5, color=colour)
            ax.set(xscale="log", yscale="log", xlim=(1,20), xlabel=r"Partonic mass $M$ (GeV)",
                   title=title)
            ax.set_xticks([1, 2, 3, 5, 8, 12, 20], ["1","2","3","5","8","12","20"])
            ax.xaxis.set_minor_locator(NullLocator())
            ax.yaxis.set_major_locator(LogLocator(base=10, numticks=9))
            ax.grid(axis="y", which="major", alpha=.22)
        axes[0].set_ylabel(r"Partonic cross section $\hat\sigma_{gg}$ (mb)")
        handles = [Line2D([], [], color=c, ls=s, lw=2.15) for c, s in styles]
        fig.legend(handles, labels, ncol=4, loc="upper center", bbox_to_anchor=(.52,.925),
                   frameon=False, handlelength=2.4, fontsize=10.5)
        fig.text(.093,.026,"Dots mark interior maxima. All curves use the same short-distance coupling.",
                 fontsize=10, color="#41464a")
        fig.savefig(out/"rates.png", dpi=170, facecolor="white")
        plt.close(fig)


def variations(out):
    # Test an alternative fit below the first lattice bin and a smooth
    # small-y continuation of the hard logarithm. Change one input at a time.
    prescriptions = {
        "central": {},
        "delayed_small_size": {"delayed": True},
        "smooth_hard_log": {"domain": Domain(log_y_min=-12., smooth_mueller_log=True)},
    }
    scan_masses = np.array([1., 2., 3., 4., 5., 6., 8., 10., 15., 20.])
    rows = []
    for name, kwargs in prescriptions.items():
        for freeze in FREEZES:
            rates = [SizeIntegral(m, freeze, **kwargs).rates()[1] for m in scan_masses]
            peak = refine_peak(freeze, 1, scan_masses, [r.sigma_mb for r in rates], **kwargs)
            rows.append(dict(prescription=name, **peak,
                             sigma_at_5_mb=rates[4].sigma_mb, sigma_at_8_mb=rates[6].sigma_mb))
        print(f"Completed variation {name}", flush=True)
    write_csv(out/"variations.csv", rows)


def checks(out):
    rows = []

    def compare(name, nf, mass, freeze, model, observable, value, reference):
        rows.append(dict(check=name, nf=nf, mass_GeV=mass, freeze_GeV=freeze, model=model,
                         observable=observable, value=value, reference=reference,
                         relative_difference=value/reference-1))

    # Reproduce the absolute partonic normalization of KMS Table 1 using
    # their coupling, before using the matched three-flavour convention.
    published = {50: 207330., 100: 1290., 150: 53.1, 200: 5.21, 300: 0.16573,
                 400: 0.01365, 500: 0.00189}
    for mass, pb in published.items():
        rate = SizeIntegral(mass, nf=4, k_at_1=4*pi/.416,
                            domain=Domain((50,42,80),8.,0.,12.)).rates()[0]
        compare("KMS Table 1", 4, mass, 0, "undamped", "sigma_pb", rate.sigma_mb*1e9, pb)

    # At y >= 1 and M < the freeze scale, k is constant over the whole
    # integral. With H=1, M^2 sigma and M <rho> must be mass independent.
    low = SizeIntegral(1., 1.45).rates()[0]
    high = SizeIntegral(1.25, 1.45).rates()[0]
    compare("constant_coupling_scaling", 3, 1.25, 1.45, "undamped",
            "M2_sigma_mb_GeV2", 1.25**2*high.sigma_mb, low.sigma_mb)
    compare("constant_coupling_scaling", 3, 1.25, 1.45, "undamped",
            "M_radius_fm_GeV", 1.25*high.mean_rho_fm, low.mean_rho_fm)

    # Check both sides of the peaks and the lowest mass. Refine all three
    # quadratures, vary the finite limits, and vary the time curvature step.
    for mass in (1., 3., 5., 8., 10.7, 20.):
        for freeze in FREEZES:
            baseline = SizeIntegral(mass, freeze)
            reference = baseline.rates()
            alternatives = {
                "fine_grid": SizeIntegral(mass, freeze, Domain((58,48,92))).rates(),
                "wider_domain": SizeIntegral(mass, freeze, Domain((58,52,92),9.,0.,12.)).rates(),
                "curvature_step_halved": baseline.rates(.04),
                "hard_log_y_min_1.5": SizeIntegral(mass, freeze, replace(Domain(),log_y_min=np.log(1.5))).rates(),
            }
            for name, pair in alternatives.items():
                for model, alt, ref in zip(MODELS, pair, reference):
                    for field in ("sigma_mb", "mean_rho_fm", "r0"):
                        compare(name, 3, mass, freeze, model, field, getattr(alt,field), getattr(ref,field))
        print(f"Completed convergence checks at {mass:g} GeV", flush=True)
    write_csv(out/"checks.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task", choices=("scan","variations","checks","all"), default="all", nargs="?")
    parser.add_argument("--output", type=Path, default=OUT)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    for name, job in (("scan",scan), ("variations",variations), ("checks",checks)):
        if args.task in (name,"all"):
            job(args.output)
