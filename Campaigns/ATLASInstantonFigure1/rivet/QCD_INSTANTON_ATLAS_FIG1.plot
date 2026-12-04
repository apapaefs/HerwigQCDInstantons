BEGIN PLOT /QCD_INSTANTON_ATLAS_FIG1/.*
LogY=0
LegendAlign=r
END PLOT

BEGIN PLOT /QCD_INSTANTON_ATLAS_FIG1/ntrk
Title=Charged track multiplicity
XLabel=$N_{\rm trk}$
YLabel=$1/N\,\mathrm{d}N/\mathrm{d}N_{\rm trk}$
END PLOT

BEGIN PLOT /QCD_INSTANTON_ATLAS_FIG1/st
Title=Scalar sum of track transverse momenta
XLabel=$S_{\rm T}$ [GeV]
YLabel=$1/N\,\mathrm{d}N/\mathrm{d}S_{\rm T}$ [GeV$^{-1}$]
END PLOT

BEGIN PLOT /QCD_INSTANTON_ATLAS_FIG1/mean_eta
Title=Mean track pseudorapidity
XLabel=$\langle\eta\rangle$
YLabel=$1/N\,\mathrm{d}N/\mathrm{d}\langle\eta\rangle$
END PLOT

BEGIN PLOT /QCD_INSTANTON_ATLAS_FIG1/mean_abs_deta
Title=Mean pairwise pseudorapidity separation
XLabel=$\langle|\Delta\eta|\rangle$
YLabel=$1/N\,\mathrm{d}N/\mathrm{d}\langle|\Delta\eta|\rangle$
END PLOT

BEGIN PLOT /QCD_INSTANTON_ATLAS_FIG1/sigma_dphi
Title=Folded pairwise azimuthal width (Rivet definition)
XLabel=$\sigma(|\Delta\phi|)$ [rad]
YLabel=$1/N\,\mathrm{d}N/\mathrm{d}\sigma(|\Delta\phi|)$ [rad$^{-1}$]
END PLOT

BEGIN PLOT /QCD_INSTANTON_ATLAS_FIG1/sigma_dphi_pairnorm
Title=Pairwise azimuthal width (candidate ATLAS reconstruction)
XLabel=$s_{\rm pair}/\sqrt{N_{\rm pair}}$ [rad]
YLabel=Normalized event density [rad$^{-1}$]
END PLOT
