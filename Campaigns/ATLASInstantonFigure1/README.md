# ATLAS-like Figure 1 analysis for QCD instantons

This Rivet 4 analysis compares particle-level Herwig and Sherpa instanton predictions at 13 TeV with the reconstructed minimum-bias distributions in Figure 1 of the ATLAS search. The black points in the overlays are digitized collision data. The simulated curves are independently normalized instanton signals. [ATLAS paper, Figure 1](https://arxiv.org/pdf/2611.22092v1#page=4)

| Task | Files and instructions |
| --- | --- |
| Run the five observables on a HepMC sample | [Rivet plugin](rivet/) |
| Generate instantons, change MPI, colour reconnection or the Herwig shower veto, or raise the Sherpa MPI ceiling | [Generator cards](cards/README.md) |
| Reproduce the comparisons from the distributed histogram inputs | [Rivet plots](plots/README.md) |
| Inspect the digitized ATLAS bin fractions | [Reference data](reference/) |
| Apply the optional tracking efficiency and smearing before event selection | [Tracking study](tracking/README.md) |

To render the nominal four-way overlay in a Rivet plotting environment, run this command from this directory. It uses the packaged histograms and the digitized ATLAS points.

```sh
python3 plots/render.py nominal --output nominal.pdf
```

## Particle-level selection

Use stable charged particles with $p_T$ above 0.1 GeV and $|\eta|<2.5$. Relative to the primary interaction at the origin, require $|d_0|<1.5$ mm and $|z_0\sin\theta|<1.5$ mm. Two such particles approximate the reconstructed primary-vertex requirement. Particles with $p_T>0.5$ GeV enter the observables. Select events with $10<S_T<20$ GeV, where $S_T$ is the scalar sum of their transverse momenta.

In paper order the panels give the charged-track multiplicity, $S_T$, mean signed track pseudorapidity, mean absolute pseudorapidity separation over distinct track pairs, and pairwise azimuthal width. The pair observables require at least two selected tracks. Unit normalization includes underflow and overflow. The displayed heights are fractions per bin.

For panel (e) the comparison plots use `PHI=PAIRNORM`. For each distinct pair $i<j$ in Rivet track order, form the signed principal angle $\phi_i-\phi_j$. For $P=N_{\rm trk}(N_{\rm trk}-1)/2$ pairs, plot the population standard deviation of these angles divided by $\sqrt P$. This is our candidate implementation of the published ATLAS description. Its exact numerical convention remains unconfirmed. The plugin default, `PHI=FOLDED`, computes the population standard deviation of the absolute pair angles.

## Generator settings

Both signals use $gg$ initial states, CT18NNLO for the hard process, an instanton mass range of 20–2895.5 GeV, and at most 29 outgoing hard partons. Herwig 7.3.0 uses VariableKKS with Random3 colour flow and the inverse-radius hard scale. Sherpa 3.1.x uses four quark flavours and the hard scale $\max(1/\rho,2\,\mathrm{GeV})$. In the raised-ceiling comparison only the AMISIC limit becomes $Q_{\rm MPI}=\max(1/\rho,10\,\mathrm{GeV})$. The Herwig veto switch is `ShowerHandler:RestrictPhasespace` in the angular-ordered shower.
