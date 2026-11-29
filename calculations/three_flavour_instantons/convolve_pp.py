"""Fold the three-flavour size-integral rates with proton gluon PDFs at 13 TeV."""
import argparse
import csv
import re
from pathlib import Path

import lhapdf
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.special import roots_legendre

from scan_size_integral import FREEZES, MODELS, OUT, write_csv
from size_integral import HBARC, LATTICE_FIT, M_OMEGA, SizeIntegral, log_damping


SQRT_S = 13000.  # GeV
KKS_PDF = "NNPDF31_nnlo_as_0118"
OTHER_PDF = "NNPDF40_nnlo_as_01180_qed"
INELASTIC_MB = 79.5  # TOTEM, arXiv:1712.06153


def first_bin_onset(rho):
    """Turn on the log of the fit weight across the lower half of the first lattice bin."""
    centre = LATTICE_FIT["first_bin_centre_momega_rho"]
    half_width = LATTICE_FIT["bin_width_over_a"] * LATTICE_FIT["a_momega"] / 2
    t = np.clip((M_OMEGA*rho - (centre-half_width))/half_width, 0., 1.)
    return t**2*(3-2*t)*log_damping(rho)


def gluon_factor(pdf, mass, scale, rapidity_rule):
    """Return 2 tau times the usual gluon luminosity integral, with tau = M²/s."""
    if (mass/SQRT_S)**2 < pdf.xMin or pdf.xMax < 1 or mass > SQRT_S:
        raise ValueError(f"Mass {mass:g} GeV requires x outside the PDF or collider range")
    q2 = scale**2
    if not pdf.q2Min <= q2 <= pdf.q2Max:
        raise ValueError(f"Scale {scale:g} GeV outside PDF support")
    nodes, weights = rapidity_rule
    y_max = np.log(SQRT_S/mass)
    # At opposite rapidities, the two x values exchange places.
    x = np.exp((nodes-1)*y_max)
    xg = np.fromiter((pdf.xfxQ2(21, xi, q2) for xi in x), float, count=len(x))
    return 2*y_max*np.dot(weights, xg*xg[::-1])


def mass_quadrature(edges, order):
    lower, upper = np.log(edges[:-1]), np.log(edges[1:])
    half = (upper-lower)[:, None]/2
    nodes, weights = roots_legendre(order)
    return (upper+lower)[:, None]/2 + half*nodes, half*weights


def kks_control(pdf, rapidity_rule):
    """Fold the original KKS Table 1 with its linear-in-M interpolation."""
    source = (Path(__file__).resolve().parents[2]/"MEInstanton.cc").read_text()

    def table(name):
        match = re.search(r"\b" + name + r"\s*=\s*\{\{(.*?)\}\}", source, re.S)
        if match is None:
            raise ValueError(f"Missing KKS array {name} in MEInstanton.cc")
        return np.fromstring(match.group(1).strip().strip(","), sep=",")

    mass, scale, sigma_pb = map(table, ("energies", "inverseRho", "crossSections"))
    reported_mb = {20: 6.32, 50: .04082, 100: 79.95e-6, 200: 105.4e-9, 500: 3.54e-12}
    cuts = np.unique(np.r_[mass, 12., 15., list(reported_mb)])
    log_mass, weights = mass_quadrature(cuts, 24)
    points = np.exp(log_mass.ravel())
    q = np.maximum(np.interp(points, mass, scale), np.sqrt(pdf.q2Min))
    factor = np.array([gluon_factor(pdf, m, mu, rapidity_rule) for m, mu in zip(points, q)])
    differential_mb = np.interp(points, mass, sigma_pb)*factor/1.e9
    bins_mb = (weights*differential_mb.reshape(weights.shape)).sum(axis=1)
    cumulative = np.r_[np.cumsum(bins_mb[::-1])[::-1], 0.]
    for cut in [10.7, 12., 15., *reported_mb]:
        value = cumulative[np.searchsorted(cuts, cut)]
        comparison = f"  ratio to Table 2 = {value/reported_mb[cut]:.4f}" if cut in reported_mb else ""
        print(f"KKS {cut:g}--{mass[-1]:g} GeV: {value:.6g} mb{comparison}")


def make_plot(edges, rates, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    with plt.rc_context({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False}):
        fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.7), sharex=True, sharey=True,
                                layout="constrained")
        fig.suptitle(r"Inclusive gluon-fusion instanton rate at $\sqrt{s}=13$ TeV", fontsize=16)
        for ax in axes:
            ax.axhspan(INELASTIC_MB-1.8, INELASTIC_MB+1.8, color="#777777", alpha=.2)
            ax.axhline(INELASTIC_MB, color="#575757", lw=1, ls=":")
            ax.set(yscale="log", xlim=(20, 1), ylim=(.1, 4.e5),
                   xticks=[20, 15, 10, 5, 1], xlabel=r"Lower mass cut $M_{\min}$ [GeV]")
            ax.grid(axis="y", which="major", alpha=.15)
            ax.text(1.3, INELASTIC_MB*1.15, "inelastic $pp$", ha="right", va="bottom",
                    color="#555555", fontsize=9)
        axes[0].set_ylabel(r"$\sigma(M_{\min}<M<20\ \mathrm{GeV})$ [mb]")
        axes[0].set_title("Large-size damping", loc="left")
        axes[1].set_title("Damped rate at low scales", loc="left")
        curves = [
            (0, KKS_PDF, 1.65, 0., "undamped", "Without damping", "#424952", "-"),
            (0, KKS_PDF, 1.65, 0., "first_bin_onset",
             "Damping from the first lattice bin", "#ae4b28", "--"),
            (0, KKS_PDF, 1.65, 0., "damped", "Fit applied at all sizes", "#176784", "-"),
            (1, KKS_PDF, 1.65, 0., "damped", "NNPDF3.1, running", "#176784", "-"),
            (1, OTHER_PDF, 1.65, 0., "damped", "NNPDF4.0 QED, running", "#ae4b28", "-."),
            (1, OTHER_PDF, 1.65, 1.45, "damped",
             r"NNPDF4.0 QED, $\alpha_s$ frozen at 1.45 GeV", "#775795", "--"),
        ]
        for panel, pdf, floor, freeze, model, label, colour, style in curves:
            rate = rates[pdf, floor, freeze, model]
            axes[panel].plot(edges[:-1], rate[:-1], color=colour, ls=style, lw=2, label=label)
        for ax in axes:
            ax.legend(loc="upper left", frameon=False, fontsize=8.8)
        fig.savefig(out/"pp_cumulative.png", dpi=180)
        plt.close(fig)


def run(rapidity_order=160, mass_order=10):
    lhapdf.setVerbosity(0)
    pdf = lhapdf.mkPDF(KKS_PDF, 0)
    rapidity_rule = roots_legendre(rapidity_order)
    kks_control(pdf, rapidity_rule)

    with (OUT/"rates.csv").open(newline="") as f:
        hard = list(csv.DictReader(f))
    mass = np.unique([float(row["mass_GeV"]) for row in hard])
    edges = np.unique(np.r_[mass, np.arange(1., 20.01, .25), 19.875, 19.9375])
    if mass[0] != edges[0] or mass[-1] != edges[-1]:
        raise ValueError("The full set of cuts must lie within the partonic mass grid")
    log_mass, weights = mass_quadrature(edges, mass_order)
    points = np.exp(log_mass.ravel())
    partonic = []
    hard_at_cut = {}
    branches = {(f, model): [] for f in FREEZES for model in MODELS}
    for row in hard:
        branches[float(row["freeze_GeV"]), row["model"]].append(
            tuple(float(row[k]) for k in ("mass_GeV", "sigma_mb", "mean_radius_fm")))
    restricted = []
    for m in mass:
        rate = SizeIntegral(m, log_size_weight=first_bin_onset).rates()[1]
        restricted.append((m, rate.sigma_mb, rate.mean_rho_fm))
    branches[0., "first_bin_onset"] = restricted
    for (freeze, model), branch in branches.items():
        m, sigma, radius = np.array(sorted(branch)).T
        if not np.array_equal(m, mass) or np.any(sigma <= 0):
            raise ValueError(f"Incomplete or nonpositive partonic rates at {freeze:g} GeV, {model}")
        # Under the external inverse-mean-radius prescription the PDF floor
        # sets the scale throughout the window for every branch.
        if np.max(HBARC/radius) > 1.65:
            raise ValueError(f"An inverse mean radius exceeds the PDF floor at {freeze:g} GeV, {model}")
        interpolator = PchipInterpolator(np.log(m), np.log(sigma), extrapolate=False)
        partonic.append(np.exp(interpolator(log_mass)))
        hard_at_cut[freeze, model] = np.exp(interpolator(np.log(edges)))
    partonic = np.array(partonic)

    def fold(member, scale):
        factor = np.fromiter((gluon_factor(member, m, scale, rapidity_rule) for m in points),
                             float, count=len(points)).reshape(weights.shape)
        bins_mb = np.sum(partonic*weights*factor, axis=2)
        sums = np.cumsum(bins_mb[:, ::-1], axis=1)[:, ::-1]
        return np.column_stack((sums, np.zeros(len(branches))))

    rates, rows = {}, []
    for name, floor in [(KKS_PDF, 1.65), (OTHER_PDF, 1.65), (KKS_PDF, 2.)]:
        central_pdf = lhapdf.mkPDF(name, 0)
        central = fold(central_pdf, floor)
        gluons_at_cut = [gluon_factor(central_pdf, m, floor, rapidity_rule) for m in edges]
        if np.any(np.diff(central, axis=1) > 0) or not np.isfinite(central).all():
            raise ValueError(f"Unexpected central cumulative rates for {name} at {floor:g} GeV")
        replicas = None
        if name == KKS_PDF and floor == 1.65:
            # Each replica describes both protons. Keep signed NNLO gluon values.
            replicas = np.array([fold(lhapdf.mkPDF(name, i), floor)
                                 for i in range(1, lhapdf.getPDFSet(name).size)])
            quantiles = np.percentile(replicas, [16, 50, 84], axis=0)
            negative = (replicas < 0.).sum(axis=0)
        for j, (freeze, model) in enumerate(branches):
            rates[name, floor, freeze, model] = central[j]
            for k, cut in enumerate(edges):
                vals = quantiles[:, j, k] if replicas is not None else ("", "", "")
                hard_mb = hard_at_cut[freeze, model][k]
                rows.append(dict(pdf_set=name, pdf_scale_GeV=floor, hard_freeze_GeV=freeze,
                                 model=model, mass_min_GeV=cut, mass_max_GeV=edges[-1],
                                 central_mb=central[j, k], hard_at_cut_mb=hard_mb,
                                 gluon_factor_at_cut=gluons_at_cut[k],
                                 dsigma_dlnM_at_cut_mb=hard_mb*gluons_at_cut[k], replica_p16_mb=vals[0],
                                 replica_median_mb=vals[1], replica_p84_mb=vals[2],
                                 negative_replicas=negative[j, k] if replicas is not None else ""))
    write_csv(OUT/"pp_rates.csv", rows)
    make_plot(edges, rates, OUT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdf-dir", help="Additional LHAPDF data directory")
    args = parser.parse_args()
    if args.pdf_dir:
        lhapdf.pathsPrepend(args.pdf_dir)
    run()
