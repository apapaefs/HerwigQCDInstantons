# Tracking response cross-check

The baseline Figure 1 plots use particle-level charged tracks. This optional calculation estimates how track losses, parameter smearing and event migrations change the shapes. It uses a factorized single-track response with an independent random stream per sample and shard. The model parameters, units and ATLAS sources are in [MODEL.md](MODEL.md).

## Run on a HepMC file

From this directory, with Rivet 4, HepMC3, a C++17 compiler and Python 3 with NumPy available, run the commands below. Supply an absolute path to your event file. The track-input plugin writes one TSV per Rivet job in the current working directory.

```bash
tracking_src="$PWD"
mkdir -p build work/shard-000
rivet-build build/RivetQCD_INSTANTON_TRACK_INPUT.so QCD_INSTANTON_TRACK_INPUT.cc
cp QCD_INSTANTON_TRACK_INPUT.info build/
export RIVET_ANALYSIS_PATH="$tracking_src/build${RIVET_ANALYSIS_PATH:+:$RIVET_ANALYSIS_PATH}"
export RIVET_INFO_PATH="$tracking_src/build${RIVET_INFO_PATH:+:$RIVET_INFO_PATH}"
cd work/shard-000
rivet -a QCD_INSTANTON_TRACK_INPUT -o counters.yoda /absolute/path/to/events.hepmc
python3 "$tracking_src/analyze_tracks.py" tracking-input.tsv observables.npz --sample herwig_on --shard 0
```

Use `herwig_on`, `herwig_off`, `sherpa_on` or `sherpa_off` for the sample, and the corresponding shard index. The saved arrays contain event IDs, nominal weights, column names and the five event observables before and after the response. A missing value identifies an event that failed the selection or had too few tracks for a pair observable. The calculation starts with tracks before event selection so an event can enter or leave the selected sample after smearing.

The [event-level shifts](tracking-shifts.tsv) and [panel (e) bin changes](panel-e-bin-shifts.tsv) summarize the four original samples. The uncertainties on changes use the paired events.
