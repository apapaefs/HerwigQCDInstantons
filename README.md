# Herwig QCD Instantons

This repository provides a Herwig 7.3.0 model for phenomenological
QCD-instanton events. Its conservative default is

```text
g g -> one q qbar pair per active flavour + additional gluons
```

and optional switches add the crossed `qg`, `qq`, `qbar-qbar`, and `q-qbar`
initial states. The repository also contains the MAMBO many-body phase-space
generator, reference Herwig cards, and a particle-level Rivet analysis. The
supplied cards use the Khoze-Krauss-Schott (KKS) calculation in
[arXiv:1911.09726](https://arxiv.org/abs/1911.09726).

The implementation is not a first-principles exclusive instanton amplitude. It
enumerates the requested high-multiplicity final states, generates their phase
space, and assigns either simple multiplicity weights or interpolated inclusive
KKS partonic rates. The non-`gg` rates, flavour selection, and shower colour
flow are explicit phenomenological models.

## Contents

- [`MEInstanton.cc`](MEInstanton.cc) and
  [`MEInstanton.h`](MEInstanton.h): process registration, matrix-element
  weights, flavour selection, scales, and colour connections.
- [`Phasespace/MamboPhasespace.cc`](Phasespace/MamboPhasespace.cc) and
  [`Phasespace/MamboPhasespace.h`](Phasespace/MamboPhasespace.h): stochastic,
  non-invertible many-body phase space with internal accept/reject unweighting.
- [`install-instantons.sh`](install-instantons.sh): validated MAMBO/core and
  contrib-plugin installation for Herwig 7.3.0.
- [`LHC-Instanton*.in`](LHC-Instanton.in): ready-to-read Herwig cards.
- The [low-mass run cards](#low-mass-flavour-mpi-and-recoil-studies) cover fixed and
  automatic flavour choices, an MPI on/off comparison, and three recoil prescriptions.
- [`Rivet/`](Rivet/README.md): analysis source, metadata, plot configuration,
  and build instructions for `QCD_INSTANTON_KKS`.
- [`Campaigns/HerwigSherpa/`](Campaigns/HerwigSherpa/README.md): reproducible
  Herwig colour-flow and shower variations versus Sherpa variable-flavour
  comparison, with parallel and resumable execution.

## Requirements

- Herwig 7.3.0 with ThePEG and LHAPDF support.
- GSL, including `gsl-config`. `VariableKKS` uses GSL's hypergeometric
  implementation while constructing its interpolation table.
- The top-level reference cards use the `NNPDF31_nnlo_as_0118` LHAPDF set.
  The low-mass Herwig cards use the central members of `CT18NNLO` and `CT14lo`.
- Rivet (optional) for the analysis plugin and Rivet-enabled cards.

## Installation

MAMBO is compiled into the Herwig core, while `MEInstanton` is a loadable
contrib plugin.

### Automatic installation

The installer checks that the source, configured build, and installation prefix
all belong to Herwig 7.3.0. It then adds MAMBO to the existing phase-space
source lists, incrementally rebuilds and installs the Herwig core, and builds
and installs `Instantons.so`:

```sh
./install-instantons.sh \
  /path/to/Herwig-7.3.0 \
  /path/to/Herwig-install
```

For a separate build tree, pass it explicitly:

```sh
./install-instantons.sh \
  --build-dir /path/to/Herwig-build \
  --jobs 8 \
  /path/to/Herwig-7.3.0 \
  /path/to/Herwig-install
```

The Herwig source must already be configured, its recorded compiler must still
be available, and its recorded prefix must be the supplied installation
directory. Existing managed files that differ from this repository are saved
under `.herwig-qcd-instantons-backup/` in the Herwig source tree before
replacement.

Run `./install-instantons.sh --help` for the complete command-line interface.

### Manual installation

Let `HERWIG_SRC` be the configured Herwig 7.3.0 source tree and activate the
corresponding installation.

#### 1. Install MAMBO

```sh
export HERWIG_SRC=/path/to/Herwig-7.3.0
source /path/to/Herwig-install/bin/activate

cp Phasespace/MamboPhasespace.cc \
   Phasespace/MamboPhasespace.h \
  "$HERWIG_SRC/MatrixElement/Matchbox/Phasespace/"
```

Add `MamboPhasespace.h` to `ALL_H_FILES` and `MamboPhasespace.cc` to
`ALL_CC_FILES` in
`$HERWIG_SRC/MatrixElement/Matchbox/Phasespace/Makefile.am`. The
[`Phasespace/Makefile.am`](Phasespace/Makefile.am) file shows the required
entries; do not replace a differently versioned Herwig makefile wholesale.

Regenerate the configured build files when required, then rebuild and install
Herwig. For an in-source build this is typically:

```sh
make -C "$HERWIG_SRC/MatrixElement/Matchbox/Phasespace"
make -C "$HERWIG_SRC" install
```

Use the corresponding build-directory paths for an out-of-source build.

#### 2. Install `MEInstanton`

Copy this repository into Herwig's `Contrib` directory and use Herwig's contrib
build machinery:

```sh
cp -R /path/to/HerwigQCDInstantons \
  "$HERWIG_SRC/Contrib/HerwigQCDInstantons"
cd "$HERWIG_SRC/Contrib"
bash make_makefiles.sh
make -C HerwigQCDInstantons
make -C HerwigQCDInstantons install
```

This installs `Instantons.so` in the active Herwig plugin directory.

### Optional Rivet plugin

From the repository or contrib checkout:

```sh
make -C Rivet
```

This creates `Rivet/RivetQCD_INSTANTON_KKS.so`.

## Quick Start

Run from the repository root so that the Rivet cards can resolve their local
`Rivet/` plugin path.

Without Rivet:

```sh
Herwig read LHC-Instanton.in
Herwig run LHC-Instanton.run -N 1000
```

With Rivet:

```sh
make -C Rivet
Herwig read LHC-Instanton-Rivet-Table3-Low.in
Herwig run LHC-Instanton-Rivet-Table3-Low.run -N 1000
```

The `-N` value overrides the event count stored in the card.

### Reference cards

| Card | Rivet | `MHatMin` | Intended use |
| --- | --- | ---: | --- |
| `LHC-Instanton.in` | No | `20 GeV` | Generator-level reference |
| `LHC-Instanton-Rivet.in` | Yes | `20 GeV` | General particle-level sample |
| `LHC-Instanton-Rivet-Table3-Low.in` | Yes | `30 GeV` | KKS low-mass region |
| `LHC-Instanton-Rivet-Table3-High.in` | Yes | `500 GeV` | KKS high-mass region |

These four cards set `MHatMax = 2895.5 GeV`, the upper edge of the KKS table.
They share the following settings.

| Component | Supplied setting |
| --- | --- |
| Matrix-element model | `KKS` |
| Flavour model | `VariableKKS`, `KKSBottomMass = 4.18 GeV` |
| Initial states | `Processes = GG` |
| Gluon convention | `GluonCounting = FinalState` |
| Gluon cap | `NAdditional = 25` |
| Common hard scale | `sHatOverN` |
| Phase space | MAMBO |
| Final-state quark masses | nominal Herwig `ParticleData` masses |
| Colour flow | `Random3` |
| Shower reconstruction | `General` |
| Multiple parton interactions | Off |

These are card choices, not the C++ interface defaults documented below.

### Low-mass flavour, MPI and recoil studies

The cards in [Inputs/LowMass](Inputs/LowMass/) generate gluon-fusion instantons
in 13 TeV proton–proton collisions with MAMBO, the angular-ordered shower
and cluster hadronization. Build `Instantons.so` from this checkout for the
new flavour modes. The hard process
uses CT18NNLO with the factorization scale set to the inverse instanton radius
(`InvRho`). The shower and MPI use CT14lo. The MPI-on cards use Herwig's
default `IdenticalToUE = -1`, so a secondary scatter can have transverse
momentum above the inverse instanton radius.

| Run card | Instanton mass [GeV] | MPI | Purpose |
| --- | ---: | :---: | --- |
| [fixed3-mpi.in](Inputs/LowMass/fixed3-mpi.in) | 10.0–10.7 | On | Fixed three-flavour KKS rate with a quark–antiquark pair for each of `u`, `d` and `s` |
| [fixed4-mpi.in](Inputs/LowMass/fixed4-mpi.in) | 10.0–10.7 | On | Fixed four-flavour KKS rate, adding a charm pair in the same window |
| [fixed3-no-mpi.in](Inputs/LowMass/fixed3-no-mpi.in) | 10.0–10.7 | Off | Matched MPI-off control for the three-flavour sample |
| [fixed5-mpi.in](Inputs/LowMass/fixed5-mpi.in) | 110–130 | On | Fixed five-flavour KKS rate with charm and bottom pairs |
| [auto-charm.in](Inputs/LowMass/auto-charm.in) | 12–22 | On | Automatic switch from three to four flavours at 15.1972 GeV |
| [auto-bottom.in](Inputs/LowMass/auto-bottom.in) | 58–85 | On | Automatic switch from four to five flavours at 69.6967 GeV |
| [recoil-shower.in](Inputs/LowMass/recoil-shower.in) | 10.7–12 | Off | Put partons on their constituent mass shells in the shower |
| [recoil-colour-connected.in](Inputs/LowMass/recoil-colour-connected.in) | 10.7–12 | Off | Set constituent masses at hadronization, sharing recoil within each colour singlet |
| [recoil-global.in](Inputs/LowMass/recoil-global.in) | 10.7–12 | Off | Set constituent masses at hadronization, sharing recoil across all partons, including beam remnants |

The first six cards use the recalculated fixed-flavour tables. In the two
automatic runs, `VariableKKS345` chooses the rate, gluon mean, scale and
outgoing flavours at each partonic mass. The recoil comparison uses the
published inclusive KKS table with `QuarkPairs Fixed` and four quark pairs.
All three recoil cards use the ordinary Herwig 7.3 cluster fissioner.

With Herwig active, run the following from the repository root. Each card
writes its own `LHC-Instanton-<card name>.run` file. The flavour cards
request 100 events and the recoil cards request 200.

```bash
Herwig read -I . Inputs/LowMass/fixed3-mpi.in
Herwig run -s 26112613 LHC-Instanton-fixed3-mpi.run
```

To reproduce the comparisons, pass the run seed explicitly. With
`-s 26112613`, the three- and four-flavour MPI-on cards generated 100 events
in 104 and 144 attempts, respectively. With `-s 26112611`, the shower,
colour-connected and global recoil cards generated 200 events in 252, 1238
and 200 attempts. The `MEInstanton` line in each `.out` file reports both
counts. These short runs measure generation efficiency.

**Lattice size weighting and the inclusive 13 TeV rate.** The Herwig tables
for `FixedKKS` and `VariableKKS345` start at 10 GeV. Lattice damping enters
in a separate calculation that integrates over both instanton sizes and folds
the resulting partonic rates with proton gluon PDFs. It covers 1–20 GeV
before showering or event selection. The fit uses $H(x)=e^{-(a x)^2}/[1+(b x)^p]$
with $x=m_\Omega\rho$. The coefficients $a,b,p$ and the first lattice bin's
centre and width come from [lattice_size_fit.json](calculations/three_flavour_instantons/lattice_size_fit.json).
The mass scan writes the partonic input for the convolution to
`lattice_damping/rates.csv`.
After changing the fit, rerun both commands below. They require NumPy, SciPy,
Matplotlib and the LHAPDF Python bindings with `NNPDF31_nnlo_as_0118` (all
members) and `NNPDF40_nnlo_as_01180_qed` (central member).

```bash
cd calculations/three_flavour_instantons
python3 -B scan_size_integral.py scan
python3 -B convolve_pp.py
```

The convolution writes the inclusive cross sections to `lattice_damping/pp_rates.csv`.
For 10–20 GeV the reference integral gives 245 mb with the size weight set to
one, 245 mb with damping starting at the first lattice bin, and 200 mb with
the fit extended to smaller sizes. These are inclusive scattering rates.
[Size integration](calculations/three_flavour_instantons/size_integral.py) ·
[PDF convolution](calculations/three_flavour_instantons/convolve_pp.py)

## Initial-State Processes

`Processes` chooses one incoming family. Its interface default and the active
setting in every supplied card are `GG`.

| Value | Incoming states |
| --- | --- |
| `GG` | `gg` only |
| `QG` | `qg` and `qbar-g` for every active flavour |
| `QQ` | Distinct-flavour `qq` and `qbar-qbar` |
| `QQbar` | Every `q_i qbar_j` flavour combination |
| `All` | All four families |

Herwig automatically constructs the beam-reversed combination for a
non-identical incoming pair. The matrix element therefore registers one
canonical ordering rather than counting `qg` and `gq` twice.

The process construction starts from one zero-mode pair per active flavour,

```text
F_N = d dbar [u ubar] [s sbar] [c cbar] [b bbar].
```

Crossing an incoming quark `q_i` removes the outgoing `qbar_i`; crossing an
incoming antiquark removes the outgoing `q_i`. For example,

```text
q_i g      -> F_N without qbar_i
q_i q_j    -> F_N without qbar_i and qbar_j
q_i qbar_j -> F_N without qbar_i and q_j
```

plus the selected number of outgoing gluons. Equal-flavour `q_i qbar_i` is
allowed and removes that complete final-state pair. Equal-flavour `q_i q_i`
and `qbar_i qbar_i` are absent because a one-instanton state supplies only one
zero-mode leg of each sign and flavour. Consequently `Processes QQ` requires
at least two active flavours when `QuarkPairs = Fixed`.

For fixed `N_f` and one gluon multiplicity, the number of canonical diagrams
is:

| Family | Diagrams |
| --- | ---: |
| `GG` | `1` |
| `QG` | `2 N_f` |
| `QQ` | `N_f (N_f - 1)` |
| `QQbar` | `N_f^2` |
| `All` | `1 + N_f + 2 N_f^2` |

Thus `All` contains 37 diagrams for `N_f=4` and 56 for `N_f=5`, before
multiplying by the number of retained gluon multiplicities. With
`VariableKKS` and `NAdditional = 25`, `All` registers 2418 canonical diagrams
and is substantially more expensive than the default `GG` sample.

### Status of non-`gg` rates

The KKS table and paper provide the inclusive `gg` partonic result. Sherpa's
instanton class can accept any pair of strong incoming partons and applies the
same table after crossing the zero-mode flavours, although its supplied
instanton cards request `gg` only. This Herwig implementation follows that
crossing construction for the optional process families.

Each enabled incoming channel receives the same interpolated KKS partonic
model and is then folded with its own PDFs. This is a phenomenological
extrapolation, not a prediction of the relative `gg`, `qg`, and two-quark hard
rates. In particular, `Processes All` sums the enabled hadronic channels; it
does not partition the tabulated `gg` rate among them. Use `GG` for the direct
KKS setup and the other values as explicit model variations.

## Gluon Multiplicity

The model first samples an integer `n_g`. `NAdditional` is the largest sampled
value, and every value from `0` through the cap is registered. The interface
default is `0`; the supplied cards use:

```text
set MEInstanton:NAdditional 25
```

This gives 26 multiplicity channels per process diagram. There is no
hard-coded ten-gluon limit. At the largest tabulated KKS mean,
`<N_g> = 12.14`, the range `0..25` contains about `99.9635%` of the ordinary
Poisson probability.

`GluonCounting` controls how `n_g` becomes a literal final-state multiplicity:

| Initial family | `FinalState` | `FixedTotal` |
| --- | ---: | ---: |
| `GG` | `n_g` | `n_g` |
| `QG` | `n_g` | `n_g + 1` |
| `QQ`, `QQbar` | `n_g` | `n_g + 2` |

`FinalState` is the default and matches Sherpa: the Poisson draw is always the
number of outgoing gluons. `FixedTotal` instead keeps the number of incoming
plus outgoing gluon legs equal to `n_g + 2`; it supplies the `n_g+1` and
`n_g+2` alternatives for quark-initiated channels. `NAdditional` always caps
the unshifted draw, so the largest literal final-state multiplicity is shifted
in `FixedTotal` mode.

`MaxFinalPartons` applies a second cap to the complete outgoing hard state
after crossed zero-mode legs and any `FixedTotal` shift have been counted. Its
interface default is `0`, which disables the extra cap and preserves the
historical behavior:

```text
set MEInstanton:MaxFinalPartons 29
```

This setting reproduces Sherpa's requirement of fewer than 30 outgoing
instanton partons. With `VariableKKS`, `FinalState`, and `NAdditional = 25`,
the effective maximum `n_g` is `21, 22, 23` for four-flavour `gg`, `qg`, and
two-fermion channels, and `19, 20, 21` for the corresponding five-flavour
channels. A nonzero cap that cannot contain the zero-mode state is rejected
during initialization.

In KKS mode the Poisson distribution is normalized over the retained
draws up to the smaller of `NAdditional` and the process-dependent
`MaxFinalPartons` bound. Changing either cap repartitions the inclusive rate
rather than changing it. `PureMultiplicity` retains its ordinary, untruncated
multiplicity factors.

## Matrix-Element Models

### `MEModeling`

Interface default: `PureMultiplicity`.

| Value | Meaning |
| --- | --- |
| `PureMultiplicity` | Flat base matrix element times the selected toy multiplicity factor |
| `KKS` | Use the published inclusive table or the selected fixed-flavour KKS calculation for the partonic rate, gluon mean and hard scale |

The supplied cards select:

```text
set MEInstanton:MEModeling KKS
```

### Pure-multiplicity parameters

`MultiplicityParametrisation` defaults to `Poisson`.

| Value | Multiplicity factor |
| --- | --- |
| `Poisson` | `mean^n * exp(-mean) / n!` |
| `Gaussian` | `exp(-(n-A)^2/B) / sqrt(pi*B)` |
| `Flat` | No multiplicity-dependent factor |
| `UserDefined` | Reserved; currently equivalent to `Flat` |

| Parameter | Default | Constraint |
| --- | ---: | --- |
| `PoissonMean` | `3.0` | `>= 0` |
| `GaussianParamA` | `5.0` | `>= 0` |
| `GaussianParamB` | `200.0` | `> 0` |

These settings do not affect `KKS`.

## Flavour Models

`QuarkPairs` controls the number of quark pairs.

| Value | Meaning |
| --- | --- |
| `Fixed` | Use `NQuarkPair`; this is the interface default |
| `Variable` | Legacy 50/50 selection between four and five pairs |
| `VariableKKS` | Scale- and mass-dependent four/five-pair probabilities used by the four top-level reference cards |
| `FixedKKS` | Fixed-flavour KKS rate, inverse radius and mean gluon count for `NQuarkPair` equal to 3, 4 or 5 |
| `VariableKKS345` | Choose the three-, four- or five-flavour calculation at the charm and bottom openings |

`NQuarkPair` is the number of active zero-mode flavour pairs before any legs
are crossed into the initial state. The interface defaults are `QuarkPairs Fixed`
and `NQuarkPair 4`. The `Fixed` option accepts one to five pairs. The top-level
reference cards select `VariableKKS`. To opt
in to a fixed-flavour calculation, set `MEModeling KKS`, `QuarkPairs FixedKKS`
and `NQuarkPair` to 3, 4 or 5. For automatic selection set `MEModeling KKS`
and `QuarkPairs VariableKKS345`. Both modes cover 10–2895.5 GeV.
The automatic mode switches when the lighter branch's inverse radius reaches
1.27 GeV for charm or 4.18 GeV for bottom. The published four/five-flavour
partition in `VariableKKS` uses `KKSBottomMass` (default 4.18 GeV).

After installing the plugin, `python3 tests/test_instanton_flavour_run.py`
checks the hard quark content of saved runs for the default and both new modes.

### `VariableKKS`

At each of the 20 KKS table nodes the implementation computes

```text
u         = sqrt(shat) * rho
rho_tilde = alpha_s(1/rho) * u / (4*pi)
S'(chi)   = rho_tilde
```

using the tabulated `alpha_s(1/rho)`, a bounded root solve, and the full KKS
valley action. With

```text
z = (2 + chi^2 + chi*sqrt(4 + chi^2))/2
```

the fermion overlap is

```text
omega = (3*pi/8) * z^(-3/2)
        * 2F1(3/2, 3/2; 4; 1 - 1/z^2).
```

The resulting `omega` values are interpolated at runtime. For
`m_b*rho > 1`,

```text
W4 = kappa4^2 * omega^8
W5 = 0
```

and otherwise

```text
W4 = kappa4^2 * (m_b*rho)^2 * omega^8
W5 = kappa5^2 * omega^10

kappa4 = 0.008
kappa5 = 0.01
```

`W4` and `W5` are normalized to probabilities, so they partition rather than
rescale the inclusive KKS cross section for each applicable incoming channel.
This preserves the published table instead of claiming separately calculated
exclusive four- and five-flavour rates. The same probabilities are used after
crossing in the optional quark-initiated models.

This differs from stock Sherpa, which uses configurable deterministic
`sqrt(shat)` thresholds for charm and bottom, `20` and `100 GeV` by default.
Herwig `VariableKKS` instead closes the bottom channel when `m_b*rho > 1`
and otherwise samples both channels according to `W4/(W4+W5)` and
`W5/(W4+W5)`. The legacy `Variable` option remains the independent 50/50
model.

## KKS Table and Scales

The original, linearly interpolated KKS tables cover

```text
10.7 GeV <= sqrt(shat) <= 2895.5 GeV
```

and both bounds are enforced. The table contains the inclusive
four-plus-five-flavour `gg` result. Its use for another incoming family has the
model status described under [Status of non-`gg` rates](#status-of-non-gg-rates).

The tabulated `alpha_s(1/rho)` values enter the `VariableKKS` construction
through the derived `chi` and `omega` interpolation table.

`FactorizationScale` is the historical interface name for the common KKS hard
scale. Its interface default is `InvRho`.

| Value | Scale |
| --- | --- |
| `InvRho` | `mu^2 = (1/rho)^2` |
| `sHat` | `mu^2 = shat` |
| `sHatOverN` | `mu^2 = shat/<N_g>` |
| `MassOverMeanNg` | `mu^2 = shat/<N_g>^2`, i.e. `mu = M_I/<N_g>` |

Both multiplicity-dependent choices use the KKS mean at `M_I = sqrt(shat)`
before drawing the number of gluons. To use the mass divided by this mean,
set the following before `saverun` and integrate a fresh grid.

```text
set /Herwig/MatrixElements/MEInstanton:FactorizationScale MassOverMeanNg
```

ThePEG uses the squared scale from `MEInstanton::scale()` for the incoming
PDFs and records it on the hard-process particles. The angular-ordered
shower sets its starting scales from the colour partners. The KKS partonic
rate has no extra power of the strong coupling evaluated at this scale.

The [common-scale examples](Campaigns/HerwigSherpa/examples/mass-over-ng/)
pair `MassOverMeanNg` in Herwig with `M/meanNg` in Sherpa. The directory
includes the Sherpa patch, both run cards and the MPI variations. The
top-level reference cards still use `sHatOverN`, corresponding to Sherpa's
`shat/N` choice with `mu = M_I/sqrt(<N_g>)`.

Non-finite or non-positive scales and phase-space Jacobians, together with
invalid interpolated factors, are rejected before division.

## Colour Models

`ColourConnections` defaults to `Simple`; the supplied cards select
`Random3`. All choices are phenomenological leading-colour assignments for
the shower and hadronization, not exact instanton colour amplitudes.

| Value | Construction |
| --- | --- |
| `Simple` | Pair same-flavour zero-mode fermion ends; make two-gluon loops and insert an odd leftover gluon into one fermion string |
| `Random` | Randomize outgoing endpoints; complete the incoming subgraph deterministically with as few outgoing ends as needed |
| `Random2` | As `Random`, but expose at most one incoming source and one distinct incoming sink to the random map |
| `Random3` | Put every incoming and outgoing endpoint in one random map |
| `QCDINSPlanar` | Pair fermion sources with sinks and place every gluon on one of the resulting open strings |

Crossing determines which colour end an incoming fermion supplies:

| Leg | Colour-map role |
| --- | --- |
| outgoing quark | source |
| outgoing antiquark | sink |
| incoming quark | sink |
| incoming antiquark | source |
| incoming or outgoing gluon | one source and one sink |

This is the convention used in Sherpa's instanton colour builder. All modes
support every process family, `NQuarkPair=1..5`, and arbitrary retained gluon
multiplicity. Every returned flow is checked to use each expected colour end
exactly once. The randomized constructions produce one-to-one maps and forbid
a gluon from connecting directly to itself.

### `Random3` and Sherpa

`Random3` uses the same broad endpoint pool as Sherpa's instanton model for
each initial state: all crossed incoming and outgoing sources and sinks
participate. The sampling algorithms differ. Herwig draws a complete valid
one-to-one map, with a deterministic matching fallback after bounded random
attempts. Sherpa selects pairs sequentially and repairs the last pair through
an outgoing leg when necessary. They therefore cover the same broad topology
class but do not assign identical probabilities to individual flows.

### `QCDINSPlanar`

`QCDINSPlanar` adapts the prescription in
[QCDINS 2.0](https://arxiv.org/abs/hep-ph/9911516). It randomly pairs the
zero-mode fermion sources with sinks, distributes all incoming and outgoing
gluons among those strings, and joins adjacent endpoints. Crossing may place
either fermion end in the initial state. Every gluon still belongs to a
component anchored by fermion ends, although an interior gluon may have only
gluons as immediate neighbours. Independent pure-gluon loops are excluded.

The motivation is a leading-`N_c` planar representation of the
colour-averaged instanton final state. It is not an exclusive colour
probability derived from the KKS amplitude. QCDINS was formulated for a DIS
`q' g` subprocess; this implementation applies its fermion-anchored string
idea to each selected crossed initial state. Compare `QCDINSPlanar` with
`Random3` as a colour-model systematic.

Each input card explains all five choices and leaves only this line active:

```text
set MEInstanton:ColourConnections Random3
```

## Phase Space and Masses

The supplied cards create MAMBO and select it with:

```text
set MEInstanton:Phasespace /Herwig/MatrixElements/Matchbox/Phasespace/MamboPS
```

MAMBO is stochastic and non-invertible. It consumes Herwig's random stream
internally and presents one dummy integration coordinate to the sampler. It
preserves the requested final-state masses, checks thresholds and convergence,
and bounds all rejection loops.

| MAMBO parameter | Default | Range | Meaning |
| --- | ---: | --- | --- |
| `MaxWeight` | `10.0` | `1e-12..1e12` | Strict accept/reject weight bound; a violation throws |
| `MaxTrials` | `100000` | `1..100000000` | Maximum attempts in each rejection loop |

For deterministic, invertible phase space, comment the MAMBO line and uncomment
the adjacent alternative:

```text
set MEInstanton:Phasespace /Herwig/MatrixElements/Matchbox/Phasespace/InvertiblePhasespace
```

The cards call `UnsetHardProcessMass` for `u,d,s,c,b` and their antiparticles.
Both phase-space choices therefore receive the same nominal Herwig
`ParticleData` masses for outgoing quarks. Incoming PDF partons retain the
massless collinear beam kinematics used by Herwig. `KKSBottomMass` remains a
separate parameter used only for flavour selection.

The comparison campaign's dipole-shower cards use a stricter five-flavour
convention: canonical quark data are massless for PDFs and initial-state
showering, while `HardProcessMass` stores the requested zero-mode masses.
`MEInstanton` then creates private physical-mass copies only for outgoing hard
quarks. Two narrow adapters preserve those copies after final-state dipole
radiation while retaining Herwig's stock splitting functions and kinematics.

## Multiple Parton Interactions

The reference cards disable multiple parton interactions to isolate the
instanton system:

```text
set /Herwig/Shower/ShowerHandler:MPIHandler NULL
```

For an MPI-on particle-level sample, comment that line and uncomment the
adjacent alternative:

```text
set /Herwig/Shower/ShowerHandler:MPIHandler /Herwig/UnderlyingEvent/MPIHandler
```

Use the same MPI choice when comparing generators. MPI contributes to all
stable-particle observables in the Rivet analysis and is distinct from pileup.

## Shower Reconstruction

Every supplied card uses:

```text
set /Herwig/Shower/KinematicsReconstructor:ReconstructionOption General
```

In a controlled Herwig 7.3.0 high-multiplicity instanton sample, the default
`Colour3` reconstruction rejected about `88%` of shower attempts.
`General` reduced the rejection rate to about `3%`. The default would
therefore select a small, strongly biased survivor population before Rivet or
any other event analysis sees the sample.

## Rivet Analysis

`QCD_INSTANTON_KKS` is a particle-level interpretation of the KKS Section 4
observables, not a Delphes or detector-level reproduction.

Object definitions:

- tracks: charged stable particles with `pT > 0.5 GeV` and `|eta| < 2.5`;
- jets: anti-`kT`, `R=0.4` particle jets with `pT > 20 GeV`;
- `jets_mreco_inclusive_eta45`: the invariant mass of all selected jets with
  `|eta| < 4.5`, retaining the original jet-system definition;
- `jets_mreco_central`: the corresponding mass using `|eta| < 2.5`, reducing
  sensitivity to forward shower and beam-remnant activity;
- `instanton_mass_truth`: the pre-shower hard-process mass
  `sqrt(x1*x2*s)` from HepMC PDF information;
- reconstructed-to-truth migration histograms for both jet acceptances;
- low track window: `25 < Mreco < 35 GeV`, with a separate
  `20 < Mreco < 30 GeV` track-`ST` histogram;
- high jet window: `320 < Mreco < 480 GeV`, retaining the inclusive
  `|eta| < 4.5` jet collection.

The analysis fills multiplicity, scalar `ST`, average pairwise
`Delta phi`, and sphericity. Sphericity is calculated after boosting the
selected tracks or jets into their combined reconstructed-system rest frame.
Only histograms with finite positive integrals are normalized to unit area.

The inclusive jet-system mass is intentionally kept as a shower-systematics
observable. Its invariant mass can be strongly increased by a moderate
forward jet because pair masses grow with `cosh(Delta eta)`. Use the central
mass and the truth-migration histograms when distinguishing hard-process mass
from forward shower or recoil effects.

Counters record accepted-event denominators and selection numerators. Rivet
cannot observe hard-process, phase-space, or shower attempts rejected before an
event reaches the analysis, so these counters are accepted-event efficiencies,
not generator-attempt efficiencies.

### Plotting

After producing a YODA file, generate HTML plus the default PDF and PNG plots
from the repository root:

```sh
unset TEXMFCNF TEXMFHOME TEXINPUTS
MPLCONFIGDIR=/private/tmp/mplconfig-rivet \
  rivet-mkhtml --no-rivet-refs \
  -c Rivet/QCD_INSTANTON_KKS.plot \
  LHC-Instanton-Rivet-Table3-Low.yoda \
  -o plots-low
```

Replace the YODA filename and output directory for another sample. Omitting
`--format`, as above, avoids installations that pass a literal `pdf,png`
string to Matplotlib instead of splitting it into two formats.

See [`Rivet/README.md`](Rivet/README.md) for standalone HepMC usage.

## Validation and Reproducibility

Read every card before starting a production run:

```sh
for card in LHC-Instanton*.in; do
  Herwig read "$card"
done
```

For a MAMBO versus invertible comparison, change only the adjacent
`Phasespace` line and keep the random seed, masses, cuts, multiplicity cap,
model settings, and integration statistics fixed. Compare integrated rates and
principal parton-level distributions within Monte Carlo uncertainty.

Generated `.run`, `.log`, `.out`, `.tex`, `.yoda`, shared-library, and
plot products are excluded from version control.
