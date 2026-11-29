// -*- C++ -*-
#ifndef Herwig_MEInstanton_H
#define Herwig_MEInstanton_H

#include "Herwig/MatrixElement/BlobME.h"
#include "Herwig/Utilities/Interpolator.h"

#include <limits>

namespace Herwig {

namespace InstantonFixedFlavour { struct Point; }

using namespace ThePEG;

/**
 * Phenomenological matrix element for QCD-instanton event generation.
 *
 * The class registers selected gluon- and quark-initiated final states built
 * from one instanton zero-mode pair per active flavour and a configurable
 * number of gluons. It can apply either a simple multiplicity model or the
 * tabulated KKS model of arXiv:1911.09726.
 *
 * @see \ref MEInstantonInterfaces "The interfaces"
 */
class MEInstanton : public BlobME {

public:
  MEInstanton();
  MEInstanton(const MEInstanton &) = default;
  ~MEInstanton() override;

  /** Validate options and construct the KKS interpolation tables. */
  void doinit() override;

  /** Synchronize the cached gluon cap at the beginning of a run. */
  void doinitrun() override;

  /** The KKS table is not assigned a fixed perturbative alpha_s order. */
  unsigned int orderInAlphaS() const override {
    return std::numeric_limits<unsigned int>::max();
  }

  unsigned int orderInAlphaEW() const override { return 0; }

  /** Return the dimensionless weight expected by BlobMEBase. */
  double me2() const override;

  /** Register the configured gluon and quark-flavour channels. */
  multimap<tcPDPair, tcPDVector> processes() const override;

  using BlobME::makeXComb;

  /** Exclude flavour channels outside this subprocess handler's mass window. */
  StdXCombPtr makeXComb(Energy maxEnergy, const cPDPair & incoming,
                        tEHPtr handler, tSubHdlPtr subprocess,
                        tPExtrPtr extractor, tCascHdlPtr ckkw,
                        const PBPair & bins, tCutsPtr cuts,
                        const DiagramVector & diagrams, bool mirror,
                        const PartonPairVec & allBins,
                        tStdXCombPtr head = tStdXCombPtr(),
                        tMEPtr me = tMEPtr()) override;

  /** Construct the selected large-Nc shower colour flow. */
  list<BlobMEBase::ColourConnection> colourConnections() const override;

  /**
   * Return the maximum base multiplicity before BlobME adds NAdditional.
   * Variable flavour modes must reserve space for five quark pairs.
   */
  size_t nOutgoing() const override;

  /** Return the fixed NQuarkPair setting. */
  size_t nQuarkPair() const { return theNQuarkPair; }

  /**
   * Return the common hard-process scale. In KKS mode this is the selected
   * FactorizationScale option; PureMultiplicity retains shat.
   */
  Energy2 scale() const override;

  void persistentOutput(PersistentOStream & os) const;
  void persistentInput(PersistentIStream & is, int version);

  /** Register the user-facing ThePEG interfaces. */
  static void Init();

protected:
  IBPtr clone() const override;
  IBPtr fullclone() const override;

private:
  MEInstanton & operator=(const MEInstanton &) = delete;

  /** Count active zero-mode flavour pairs in the selected subprocess. */
  size_t currentNQuarkPairs() const;

  /** Count incoming gluons in the selected subprocess. */
  size_t currentNIncomingGluons() const;

  /** Count outgoing gluons in the selected subprocess. */
  size_t currentNFinalGluons() const;

  /** Convert incoming content into the selected outgoing-gluon shift. */
  size_t gluonMultiplicityShift(size_t nIncomingGluons) const;

  /** Return the largest unshifted draw allowed by both multiplicity caps. */
  size_t gluonMultiplicityMaximum(size_t nOutgoingQuarks,
                                  size_t nIncomingGluons) const;

  /** Return the unshifted multiplicity to which the model weight applies. */
  size_t currentGluonMultiplicity() const;

  /** Return the process-dependent maximum unshifted multiplicity. */
  size_t currentGluonMultiplicityMaximum() const;

  /** Inclusive range of zero-mode pair counts registered for this run. */
  pair<size_t, size_t> quarkPairRange() const;

  /** Rate, gluon mean and instanton scale at the requested mass in GeV. */
  InstantonFixedFlavour::Point kksPoint(double massGeV) const;

  /** Build interpolators for the KKS table and derived fermion overlap. */
  void setupInterpolators();

  /**
   * Build private outgoing quark data when HardProcessMass differs from the
   * canonical PDF/shower mass. This keeps five-flavour incoming quarks
   * massless without discarding the requested zero-mode masses.
   */
  void setupHardOutgoingQuarks();

  /** Fixed number of quark pairs used by QuarkPairs=Fixed. */
  size_t theNQuarkPair;

  /** Cached maximum number of additional gluons. */
  size_t theNgluonMax;

  /** Maximum literal outgoing hard partons; zero disables this extra cap. */
  size_t theMaxFinalPartons;

  /** PureMultiplicity gluon-distribution option. */
  unsigned int theMultiplicityOption;

  /** Matrix-element model option. */
  unsigned int theModelOption;

  /** Enabled family of incoming partonic subprocesses. */
  unsigned int theProcessOption;

  /** Convention relating sampled and outgoing gluon multiplicities. */
  unsigned int theGluonCountingOption;

  /** Parameters of the PureMultiplicity Gaussian distribution. */
  double theGaussianParamA;
  double theGaussianParamB;

  /** Mean of the PureMultiplicity Poisson distribution. */
  double thePoissonMean;

  /** Shower colour-flow option. */
  unsigned int theColourOption;

  /** Common KKS hard-scale option. */
  unsigned int theScaleOption;

  /** Flavour model selected by QuarkPairs. */
  unsigned int theQuarkPairOption;

  /** Bottom mass entering the KKS active-flavour condition. */
  Energy theKKSBottomMass;

  /**
   * Optional physical-mass copies used only for outgoing zero-mode quarks.
   * An empty vector means that the canonical ParticleData are used.
   */
  PDVector theHardOutgoingQuarks;

  /** Interpolators for the published and derived KKS table columns. */
  Interpolator<double, double>::Ptr theInverseRhoInterpolator;
  Interpolator<double, double>::Ptr theAlphaSInterpolator;
  Interpolator<double, double>::Ptr theMeanGluonsInterpolator;
  Interpolator<double, double>::Ptr theCrossSectionInterpolator;
  Interpolator<double, double>::Ptr theFermionOverlapInterpolator;
};

} // namespace Herwig

#endif // Herwig_MEInstanton_H
