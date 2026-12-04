# Particle-level Rivet plugin

Build with an activated Rivet 4 environment and a C++ compiler compatible with that installation. The original production used Rivet 4.1.2 and YODA 2.1.2. These commands start in this directory. Set `plugin_dir` to an absolute output path.

```sh
plugin_dir="$PWD/build"
mkdir -p "$plugin_dir"
rivet-build "$plugin_dir/RivetQCD_INSTANTON_ATLAS_FIG1.so" QCD_INSTANTON_ATLAS_FIG1.cc
cp QCD_INSTANTON_ATLAS_FIG1.info QCD_INSTANTON_ATLAS_FIG1.plot "$plugin_dir/"
export RIVET_ANALYSIS_PATH="$plugin_dir${RIVET_ANALYSIS_PATH:+:$RIVET_ANALYSIS_PATH}"
export RIVET_INFO_PATH="$plugin_dir${RIVET_INFO_PATH:+:$RIVET_INFO_PATH}"
export RIVET_PLOT_PATH="$plugin_dir${RIVET_PLOT_PATH:+:$RIVET_PLOT_PATH}"
```

Use the same environment for analysis of generated HepMC events or when invoking Rivet inside a generator. The five-panel comparisons use `QCD_INSTANTON_ATLAS_FIG1:PHI=PAIRNORM`. The default `PHI=FOLDED` computes the width of the folded azimuthal separations. `ROWS=1` writes nominal weights and accepted track azimuths to `fig1_selected_tracks.tsv` in the working directory. Give each production shard its own directory or set `ROWS=0`.

## Smoke check

The included HepMC3 fixture contains two synthetic proton–proton events. One passes the cuts with four charged pions, each with transverse momentum 3.1 GeV. Their azimuths straddle the wrap at ±π. The other event falls below the 10 GeV scalar-sum cut. Run both estimators and check the counters, the five filled bins and the unit areas.

```sh
rivet -a QCD_INSTANTON_ATLAS_FIG1:PHI=PAIRNORM:ROWS=0 \
      -a QCD_INSTANTON_ATLAS_FIG1:PHI=FOLDED:ROWS=0 \
      -o "$plugin_dir/smoke.yoda" smoke.hepmc
python3 check_smoke.py "$plugin_dir/smoke.yoda"
```
