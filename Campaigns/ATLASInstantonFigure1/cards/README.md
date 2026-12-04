# Generator cards for the Figure 1 comparison

Both generators produce gluon-initiated instantons in 13 TeV proton collisions, with a generated instanton mass of 20–2895.5 GeV and CT18NNLO member 0 for the hard process. Both cards select the Rivet option `PHI=PAIRNORM` used for the talk. The first four panels use the original analysis definitions. Panel (e) uses our candidate pairwise azimuthal estimator. See the [analysis build and smoke test](../rivet/README.md).

Use the shell in which you built the plugin and exported its Rivet paths. Make the CT18NNLO central grid available on `LHAPDF_DATA_PATH`. The underlying-event PDFs are CT14lo in Herwig and PDF4LHC21_40_pdfas member 0 in Sherpa. Start the examples below in this directory. Each run gets its own working directory for integration files, YODA output and the selected-track table.

```sh
cards_dir="$PWD"
run_root=$(mktemp -d)
```

## Herwig 7.3.0

Install the repository's MAMBO phase-space implementation and `Instantons.so` with the [Herwig installation instructions](../../../README.md). The card uses the unpolarized `VariableKKS` model, `Random3` colour connections, the inverse-radius hard scale, and the angular-ordered shower with General reconstruction. The nominal setup uses native MPI, baryonic colour reconnection and the shower emission veto.

Pick a profile and generate a sample. The integration seed is 61201001. Use an independent generation seed for each subsequent shard.

```sh
profile=nominal
mkdir -p "$run_root/herwig-$profile"
cd "$run_root/herwig-$profile"
Herwig read -I "$cards_dir/herwig" "$cards_dir/herwig/$profile.in"
Herwig run -N 12500 -s 61202000 Figure1.run
```

| Profile | MPI | Colour reconnection | Shower emission veto |
| --- | --- | --- | --- |
| `nominal` | on | on | on |
| `mpi-off` | off | on | on |
| `mpi-off-cr-off` | off | off | on |
| `mpi-off-cr-off-veto-off` | off | off | off |
| `mpi-on-cr-on-veto-off` | on | on | off |

The profiles all read [the common settings](herwig/settings.in). The veto switch is `/Herwig/Shower/ShowerHandler:RestrictPhasespace`. The hard process sets `NAdditional=25` and `MaxFinalPartons=29`, giving at most 21 outgoing gluons with four quark pairs or 19 with five. The production used 48 nominal shards of 12,500 events. Generated `Figure1.run` files depend on the installed plugin and should be rebuilt from the card for each profile.

## Sherpa 3.1.x

The [base card](sherpa/Sherpa.yaml) uses the four-flavour instanton model at [commit 4207cc9b8063](https://gitlab.com/sherpa-team/sherpa/-/commit/4207cc9b80636536ebd7d5060611caa613dfce94), with the CSS shower, Ahadic fragmentation, Amisic MPI and colour reconnection. The KKS interpolation table is included in the card. The total multiplicity limit is 29 hard outgoing partons. Both the hard scale and the shower starting scale are bounded below at 2 GeV.

To reproduce the campaign build, use a fresh checkout of that Sherpa revision. The compatibility patch handles the upper KKS table endpoint and permits the Rivet 4.1.2/HepMC3 3.2.5 combination used in production. The second patch adds a configurable AMISIC ceiling with the nominal behaviour as its default. Supply the Rivet, HepMC3 and LHAPDF installation prefixes through `CMAKE_PREFIX_PATH`.

```sh
cd "$run_root"
git clone https://gitlab.com/sherpa-team/sherpa.git sherpa-src
git -C sherpa-src checkout --detach 4207cc9b80636536ebd7d5060611caa613dfce94
git -C sherpa-src apply "$cards_dir/sherpa/compatibility.patch" "$cards_dir/sherpa/mpi-ceiling.patch"
cmake -S sherpa-src -B sherpa-build -DCMAKE_INSTALL_PREFIX="$run_root/sherpa-install" \
  -DSHERPA_ENABLE_RIVET=ON -DSHERPA_ENABLE_HEPMC3=ON -DSHERPA_ENABLE_LHAPDF=ON \
  -DSHERPA_ENABLE_OPENLOOPS=OFF -DSHERPA_ENABLE_MPI=OFF
cmake --build sherpa-build --parallel 4
cmake --install sherpa-build
sherpa_exe="$run_root/sherpa-install/bin/Sherpa"
```

The CMake option `SHERPA_ENABLE_MPI` controls parallel processing. Multiple parton interactions in the event are controlled by `MI_HANDLER` in the run card.

```sh
mkdir -p "$run_root/sherpa-nominal"
cd "$run_root/sherpa-nominal"
"$sherpa_exe" -e 5000 -R 20261201 "$cards_dir/sherpa/Sherpa.yaml"
```

Pass any override cards **after** `Sherpa.yaml` on the same command line. Use a separate run directory and a fresh generation seed for each sample.

| Variation | Additional card(s), in order |
| --- | --- |
| MPI off, colour reconnection on | `mpi-off.yaml` |
| MPI and colour reconnection off | `mpi-off.yaml cr-off.yaml` |
| MPI and colour reconnection on, raised ceiling | `mpi-ceiling-10.yaml` |

For example, the raised-ceiling sample uses

```sh
mkdir -p "$run_root/sherpa-ceiling-10"
cd "$run_root/sherpa-ceiling-10"
"$sherpa_exe" -e 5000 -R 20261202 "$cards_dir/sherpa/Sherpa.yaml" "$cards_dir/sherpa/mpi-ceiling-10.yaml"
```

The raised ceiling is $Q_{\rm MPI}=\max(1/\rho,10\,\mathrm{GeV})$. The patch continues to use the original signal scale for the proton overlap. The nominal and raised Sherpa production samples each used 100 shards of 5,000 events. To combine independent shards from the **same** generator configuration, run `rivet-merge --equiv -o merged.yoda.gz shard-*/sherpa.yoda.gz` (for Herwig, use `shard-*/fig1.yoda`).
