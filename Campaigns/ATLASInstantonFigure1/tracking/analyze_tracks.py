"""Apply the tracking response before event selection, preserving the before/after pairing."""

import argparse
import gzip
from itertools import islice
from pathlib import Path

import numpy as np
from response import apply_response, smear_impact


SAMPLES = ("sherpa_on", "sherpa_off", "herwig_on", "herwig_off")
PANELS = ("ntrk", "st", "mean_eta", "mean_abs_deta", "sigma_dphi")
BASE_SEED = 20261201
BATCH_SIZE = 512


def event_observables(weights, event_index, keep, pt, eta, phi):
    """Reapply the vertex, track and ST cuts, then compute the five unbinned values."""
    nevents = len(weights)
    vertex = keep & (np.abs(eta) < 2.5) & (pt > 0.1)
    vertex_count = np.bincount(event_index[vertex], minlength=nevents)
    selected = vertex & (pt > 0.5)
    event = event_index[selected]
    count = np.bincount(event, minlength=nevents)
    st = np.bincount(event, weights=pt[selected], minlength=nevents)
    active = (vertex_count >= 2) & (st > 10) & (st < 20)
    values = np.full((nevents, len(PANELS)), np.nan)
    values[active, 0] = count[active]
    values[active, 1] = st[active]
    eta, phi = eta[selected], phi[selected]
    etasum = np.bincount(event, weights=eta, minlength=nevents)
    values[active, 2] = etasum[active] / count[active]

    start = count.cumsum() - count
    for n in np.unique(count[active & (count >= 2)]):
        events = np.flatnonzero(active & (count == n))
        tracks = start[events, None] + np.arange(n)
        i, j = np.triu_indices(n, k=1)
        pair_eta = eta[tracks]
        values[events, 3] = np.abs(pair_eta[:, i] - pair_eta[:, j]).mean(axis=1)
        pair_phi = phi[tracks]
        delta = pair_phi[:, i] - pair_phi[:, j]
        signed = np.pi - (np.pi - delta) % (2*np.pi)
        values[events, 4] = signed.std(axis=1) / np.sqrt(len(i))
    return values


def batches(path, rng):
    open_rows = gzip.open if path.suffix == ".gz" else open
    with open_rows(path, "rb") as stream:
        if not stream.readline().startswith(b"event\tweight\tntrk\tpt_GeV eta phi_rad"):
            raise ValueError(f"Unknown track layout in {path}")
        while lines := list(islice(stream, BATCH_SIZE)):
            ids, weights, counts, particles = zip(*(line.split(b"\t", 3) for line in lines))
            ids = np.asarray(ids, dtype=np.int64)
            weights = np.asarray(weights, dtype=float)
            counts = np.asarray(counts, dtype=np.int64)
            flattened = b" ".join(particles).strip()
            tracks = np.fromstring(flattened, sep=" ").reshape(-1, 6) if flattened else np.empty((0, 6))
            if len(tracks) != counts.sum() or not np.isfinite(tracks).all() or not np.isfinite(weights).all():
                raise ValueError(f"Invalid track rows in {path}")
            pt, eta, phi, d0, z0sin, _ = tracks.T
            event = np.repeat(np.arange(len(weights)), counts)
            prompt = (d0 < 1.5) & (np.abs(z0sin) < 1.5)
            before = event_observables(weights, event, prompt, pt, eta, phi)
            keep, rpt, reta, rphi = apply_response(pt, eta, phi, rng)
            rd0, rz0sin = smear_impact(pt, eta, d0, z0sin, rng)
            passes_impact = (np.abs(rd0) < 1.5) & (np.abs(rz0sin) < 1.5)
            after = event_observables(weights, event, keep & passes_impact, rpt, reta, rphi)
            yield ids, weights, before, after


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rows", type=Path, help="Track input TSV, optionally compressed with gzip")
    parser.add_argument("output", type=Path, help="Paired NumPy event arrays (.npz)")
    parser.add_argument("--sample", choices=SAMPLES, required=True)
    parser.add_argument("--shard", type=int, default=0, help="Non-negative shard index for the random stream")
    args = parser.parse_args()
    if args.shard < 0:
        parser.error("--shard must be non-negative")
    rng = np.random.default_rng(np.random.SeedSequence([BASE_SEED, SAMPLES.index(args.sample), args.shard]))
    chunks = list(batches(args.rows, rng))
    if not chunks:
        parser.error("the source contains no events")
    ids, weights, before, after = map(np.concatenate, zip(*chunks))
    with args.output.open("wb") as output:
        np.savez_compressed(output, ids=ids, weights=weights, before=before, after=after, panels=PANELS)


if __name__ == "__main__":
    main()
