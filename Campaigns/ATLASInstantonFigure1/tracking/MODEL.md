# ATLAS tracking response used in the Figure 1 comparison

This is a parametrized single-track response. The efficiency comes from the ATLAS Run 2 minimum-bias simulation for the **Tight Primary** working point used in the instanton paper. The resolution model comes from ATLAS inner-detector design simulations. The resulting curves quantify a possible detector shift in our particle-level instanton predictions. The instanton analysis used Geant4 simulation, hit-level reconstruction and vertexing. [Instanton search, event and track selection](https://arxiv.org/html/2611.22092v1#S0.F1) · [ATLAS Run 2 tracking note](https://atlas.web.cern.ch/Atlas/GROUPS/PHYSICS/PUBNOTES/ATL-PHYS-PUB-2015-051/)

## Reconstruction efficiency

Each truth track is accepted with an independent Bernoulli draw. Figure 1 of the ATLAS tracking note gives two one-dimensional projections from simulated minimum-bias events at 13 TeV. The projections are functions of the **truth** transverse momentum and pseudorapidity. They include track finding and the Tight Primary silicon-hit requirements. The note imposes a 400 MeV reconstructed-track threshold and $|\eta|<2.5$. Its primary-particle definition includes directly produced charged particles with lifetime above 300 ps and daughters of directly produced particles with lifetimes below 30 ps. We use the efficiency as a proxy for the charged particles in the Rivet sample and apply the impact-parameter cuts separately. [ATLAS note, sections 3–4](https://cds.cern.ch/record/2110140/files/ATL-PHYS-PUB-2015-051.pdf#page=3)

For this study the two-dimensional probability is approximated by

$$
\epsilon(p_T,\eta)=\frac{f(p_T)\,g(|\eta|)}{0.7859784}.
$$

Here $f$ and $g$ interpolate the digitized red Tight Primary markers linearly between bin centres. The denominator is the arithmetic mean of the 25 equal-width, signed-$\eta$ bins in the published $\eta$ projection. The positive and negative bins are averaged at the same $|\eta|$. This normalization reproduces $f$ when averaging over those bin centres with equal weights. The published projections do not determine the joint $p_T,\eta$ dependence. The factorization and angular weighting are choices of this model. The arrays of knots and endpoint rules are in [response.py](response.py). [ATLAS efficiency versus $\eta$](https://atlas.web.cern.ch/Atlas/GROUPS/PHYSICS/PUBNOTES/ATL-PHYS-PUB-2015-051/fig_01a.pdf) · [ATLAS efficiency versus $p_T$](https://atlas.web.cern.ch/Atlas/GROUPS/PHYSICS/PUBNOTES/ATL-PHYS-PUB-2015-051/fig_01b.pdf)

The pseudorapidity projection falls from 86.3% at $\eta=0$ to 62.7% at $|\eta|=2.4$. The momentum projection rises from 72.5% at 0.45 GeV to 85.2% at 4.5 GeV. The model holds that last value above 4.5 GeV. A track with $p_T=0.5$ GeV has reconstruction probability 82.8% at $\eta=0$ and 60.2% at $|\eta|=2.4$. At 1 GeV those probabilities are 88.8% and 64.6%. These probabilities precede the reconstructed 500 MeV, $|\eta|$ and impact-parameter cuts. [ATLAS tracking note, Figure 1 and Table 1](https://cds.cern.ch/record/2110140/files/ATL-PHYS-PUB-2015-051.pdf#page=5)

The two-track vertex proxy also uses tracks down to 100 MeV. For the low-$p_T$ turn-on, $f$ uses the first nine $p_T$ bins in ATLAS's separate 13 TeV low-pileup study, which used looser hit requirements and included track-impact cuts. We use only the momentum dependence of this curve. Its highest soft knot, at 0.375 GeV, is scaled from 0.7693 to the first Tight Primary knot's value, 0.72482 at 0.45 GeV. The same scale is applied to its other eight knots. The interval between those two knots is constant. The first soft-bin value is extended to 0.1 GeV, and the efficiency is set to zero for lower truth momenta. This extension approximates low-momentum vertex tracks, including the efficiency close to the threshold. The efficiency at the edge of the last $\eta$ bin is extended to the input boundary $|\eta|<2.7$ so a track can smear into the analysis acceptance. Final cuts use the reconstructed momentum and direction. [ATLAS low-$p_T$ study, section 3 and Figure 3(a)](https://arxiv.org/pdf/1606.01133#page=8)

## Smearing

At fixed truth $p_T,\eta$, the model adds independent zero-mean Gaussian fluctuations to inverse transverse momentum, azimuth, $\cot\theta$, transverse impact parameter $d_0$, and longitudinal impact parameter $z_0\sin\theta$. The widths follow ATLAS's tracking-performance parameterization

$$
\sigma_X=\sqrt{a_X^2+(a_X p_X/p_T)^2}.
$$

The table gives the intrinsic width $a_X$ and crossover momentum $p_X$. ATLAS derived the momentum and angular resolutions using isolated muons and the impact-parameter resolutions using isolated pions in an idealized detector. We use them for every charged-particle species. For intermediate $|\eta|$ we interpolate $a_X$ and $a_Xp_X$ separately between the bin centres, 0.375 and 1.625. Outside that interval we use the nearer endpoint's coefficients. This provides a smooth approximation across the inner detector and extrapolates the resolutions to the low momenta used for vertex counting. [ATLAS expected inner-detector performance, Eq. (1) and Table 3](https://cds.cern.ch/record/1159566/files/Tracking%20%28p15%29.pdf#page=7)

| Parameter $X$ | Central $a_X$ | Central $p_X$ [GeV] | Forward $a_X$ | Forward $p_X$ [GeV] |
| --- | ---: | ---: | ---: | ---: |
| $q/p_T$ for unit charge | 0.00034 GeV$^{-1}$ | 44 | 0.00041 GeV$^{-1}$ | 80 |
| $\phi$ | 0.070 mrad | 39 | 0.092 mrad | 49 |
| $\cot\theta$ | 0.0007 | 5 | 0.0012 | 10 |
| $d_0$ | 0.010 mm | 14 | 0.012 mm | 20 |
| $z_0\sin\theta$ | 0.091 mm | 2.3 | 0.071 mm | 3.7 |

For these charge-insensitive shapes the symmetric curvature fluctuation is applied to $1/p_T$, and $p_T^{\rm reco}$ is obtained from the reciprocal absolute curvature. We wrap the smeared $\phi$ around the circle and use $\eta^{\rm reco}=\operatorname{asinh}[(\cot\theta)^{\rm reco}]$. At 1 GeV the central and forward fractional momentum widths are 1.50% and 3.28%, and the azimuthal widths are 2.73 and 4.51 mrad. The corresponding $d_0$ widths are 0.140 and 0.240 mm and the $z_0\sin\theta$ widths are 0.228 and 0.272 mm. A symmetric Gaussian on the unsigned transverse impact distance has the same acceptance under an absolute cut as smearing its signed value. [ATLAS tracking parameterization, Table 3](https://cds.cern.ch/record/1118445/files/ATL-PHYS-PUB-2009-002.pdf#page=7)

## Scope of the comparison

Track thinning changes the multiplicity and every pair containing a lost track. Smearing can also move tracks across the $p_T$, $|\eta|$ and impact-parameter cuts. Recomputing the event selection allows events to migrate in both directions across $10<S_T<20$ GeV. The comparison uses the same candidate signed-pair width in both analysis chains. The model omits fake and duplicate tracks, material-generated secondary tracks, non-Gaussian resolution tails, parameter correlations, hit sharing, explicit trigger and vertex reconstruction, and pileup. A reconstruction from hits or a response measured for this instanton analysis could give a different shift. The curves use central model parameters; Monte Carlo errors describe event statistics.
