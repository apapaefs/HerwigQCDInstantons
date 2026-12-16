# A common instanton factorisation scale

The two examples use $\mu_F = M_I/\langle n_g\rangle$ for gluon-fusion
instantons in 13 TeV proton collisions. They interpolate the KKS mean linearly
in the invariant mass before sampling the gluon multiplicity. For example,
the 22.9 GeV node gives $\langle n_g\rangle=5.44$ and $\mu_F\simeq 4.210$ GeV.
The hard PDFs are the central CT18NNLO set. Both cards generate 300 events
with MPI and colour reconnection on. Run each variation in a separate directory
with a fresh integration.

## Herwig 7.3.0

After [installing the updated plugin](../../../../README.md), make CT18NNLO
and CT14lo available to LHAPDF. Start at the repository root.

```sh
repo="$PWD"
work=$(mktemp -d)
cd "$work"
Herwig read -I "$repo" "$repo/Campaigns/HerwigSherpa/examples/mass-over-ng/Herwig.in"
Herwig run -s 73099999 MassOverMeanNg.run
```

[Herwig.in](Herwig.in) uses the four- or five-flavour `VariableKKS` model,
`Random3` colour connections, general kinematic reconstruction and the angular-ordered
shower. Check for `3 [MassOverMeanNg]` during the read step. The matrix element
returns $\mu_F^2=\hat{s}/\langle n_g\rangle^2$. The angular shower still sets
its starting scales from colour partners. Its emission veto and the secondary
scattering scales follow the usual Herwig prescriptions.

For the original Herwig prediction replace `MassOverMeanNg` on the
`FactorizationScale` line by `InvRho`, which uses $1/\rho$ without the
2 GeV minimum. The separate `sHatOverN` setting gives $M_I/\sqrt{\langle n_g\rangle}$.

## Sherpa 3.1.x

The [patch](mass-over-ng.patch) adds `INSTANTON_SCALE_CHOICE: M/meanNg` to
[Sherpa 3.1.x at 4207cc9b8063](https://gitlab.com/sherpa-team/sherpa/-/commit/4207cc9b80636536ebd7d5060611caa613dfce94)
and handles the upper endpoint of the interpolation table. [Sherpa.yaml](Sherpa.yaml)
uses four quark flavours, the CSS shower, Ahadic and AMISIC.

Sherpa interpolates the fourth column of `INSTANTON_XSECS` linearly in $M_I$.
With `SCALES: Democratic` and unit scale factors, the primary process uses
$\mu_F=\mu_R=\mu_Q=\max(M_I/\langle n_g\rangle,2\,\mathrm{GeV})$.
The 2 GeV minimum is inactive for the mass range in the card.
AMISIC uses $\mu_Q$ as the upper limit on the transverse momentum of
secondary scatters. The existing `shat/N` option still divides $M_I$ by
$\sqrt{\langle n_g\rangle}$.

Start in this directory with C++17 and Fortran compilers, CMake, libzip and
LHAPDF 6.4 or later available. Install the central members of `CT18NNLO` and
`PDF4LHC21_40_pdfas`.
The following commands build a separate copy of Sherpa and run the example
without a Rivet analysis.

```sh
example="$PWD"
work=$(mktemp -d)
cd "$work"
git clone https://gitlab.com/sherpa-team/sherpa.git src
git -C src checkout --detach 4207cc9b80636536ebd7d5060611caa613dfce94
git -C src apply --check "$example/mass-over-ng.patch"
git -C src apply "$example/mass-over-ng.patch"
cmake -S src -B build -DCMAKE_INSTALL_PREFIX="$work/install" -DSHERPA_ENABLE_LHAPDF=ON
cmake --build build --parallel 4
cmake --install build
"$work/install/bin/Sherpa" "$example/Sherpa.yaml"
```

Check that the run loads the patched library and reports `M/meanNg`. An
unpatched build of this revision falls back to the inverse radius for an
unrecognised scale name. For the original Sherpa scale set
`INSTANTON_SCALE_CHOICE: 1/rho`. The 2 GeV minimum then applies.

## Figure 1 variations

For Herwig, edit the three switches in [Herwig.in](Herwig.in) before integration.
The MPI-on value is `/Herwig/UnderlyingEvent/MPIHandler`. The two
`RestrictPhasespace` settings vary the emission veto with the shower active.

| MPIHandler | ColourReconnection | RestrictPhasespace |
| --- | --- | --- |
| on | Yes | Yes |
| NULL | Yes | Yes |
| NULL | No | Yes |
| NULL | No | No |
| on | Yes | No |

For Sherpa, the two MPI-off settings use `MI_HANDLER: None` with
`COLOUR_RECONNECTIONS: {MODE: true}` or `{MODE: false}`.
To run the second MPI-on setting, also apply [mpi-ceiling.patch](mpi-ceiling.patch)
with `git -C src apply "$example/mpi-ceiling.patch"` before building. Add
`AMISIC: {INSTANTON_MPI_CEILING_MIN: 10.0}` to the nominal card. This changes
the upper limit on secondary transverse momenta to $\max(\mu_Q,10\,\mathrm{GeV})$.
The overlap model continues to use the primary scale.
