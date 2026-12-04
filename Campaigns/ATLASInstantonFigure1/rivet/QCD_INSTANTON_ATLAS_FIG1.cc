// Particle-level counterpart of ATLAS Figure 1, arXiv:2611.22092.
#include "Rivet/Analysis.hh"
#include "Rivet/Projections/ChargedFinalState.hh"

#include <fstream>
#include <iomanip>

namespace Rivet {

  class QCD_INSTANTON_ATLAS_FIG1 : public Analysis {
  public:
    RIVET_DEFAULT_ANALYSIS_CTOR(QCD_INSTANTON_ATLAS_FIG1);

    void init() {
      declare(ChargedFinalState(Cuts::pT > 100*MeV && Cuts::abseta < 2.5), "charged");
      book(_generated, "generated");
      book(_selected, "selected");
      book(_withPairs, "selected_with_pairs");
      book(_mpiVertices, "sherpa_mpi_vertices");
      book(_withMPI, "sherpa_events_with_mpi");
      book(_ntrk, "ntrk", 23, 3., 26.);
      book(_st, "st", 5, 10., 20.);
      book(_meanEta, "mean_eta", 40, -2.5, 2.5);
      book(_meanDEta, "mean_abs_deta", 40, 0., 2.5);
      _pairNormalized = getOption<std::string>("PHI", "FOLDED") == "PAIRNORM";
      // The candidate uses the published display range. Include overflow at finalize.
      if (_pairNormalized)
        book(_sigmaDPhi, "sigma_dphi_pairnorm", 20, 0., 0.5);
      else
        book(_sigmaDPhi, "sigma_dphi", 64, 0., 1.6);
      _saveTracks = getOption<int>("ROWS", 1);
    }

    void analyze(const Event& event) {
      _generated->fill();
      const auto gen = event.genEvent();
      // Sherpa maps each extra hard collision to HepMC vertex status 2.
      size_t nMPI = 0;
      for (const auto& vertex : gen->vertices())
        if (vertex->status() == 2) ++nMPI;
      if (nMPI) {
        _withMPI->fill();
        _mpiVertices->fill(nMPI);
      }

      Particles tracks;
      double st = 0., sumEta = 0.;
      size_t nVertexTracks = 0;
      for (const Particle& p : apply<ChargedFinalState>(event, "charged").particles()) {
        const Vector3 perigee = p.closestApproach();
        if (perigee.perp() >= 1.5*mm || std::abs(perigee.z()*std::sin(p.theta())) >= 1.5*mm)
          continue;
        ++nVertexTracks;
        if (p.pT() <= 500*MeV) continue;
        tracks.push_back(p);
        st += p.pT()/GeV;
        sumEta += p.eta();
      }
      if (nVertexTracks < 2 || st <= 10. || st >= 20.) return;
      _selected->fill();
      _ntrk->fill(tracks.size());
      _st->fill(st);
      _meanEta->fill(sumEta/tracks.size());

      if (_saveTracks) {
        if (!_rows.is_open()) {
          _rows.exceptions(std::ios::failbit | std::ios::badbit);
          _rows.open("fig1_selected_tracks.tsv");
          _rows << "event\tweight\tntrk\tphi_rad\n";
        }
        _rows << gen->event_number() << '\t' << std::setprecision(17)
              << event.weights()[0] << '\t' << tracks.size() << '\t';
        for (size_t i = 0; i < tracks.size(); ++i)
          _rows << (i ? "," : "") << std::setprecision(9) << tracks[i].phi();
        _rows << '\n';
      }

      if (tracks.size() < 2) return;
      _withPairs->fill();
      size_t pairs = 0;
      double sumDEta = 0., meanPhi = 0., phiM2 = 0.;
      for (size_t i = 0; i < tracks.size(); ++i) {
        for (size_t j = i + 1; j < tracks.size(); ++j) {
          ++pairs;
          sumDEta += std::abs(tracks[i].eta() - tracks[j].eta());
          const double angle = deltaPhi(tracks[i], tracks[j], _pairNormalized);
          const double delta = angle - meanPhi;
          meanPhi += delta/pairs;
          phiM2 += delta*(angle - meanPhi);
        }
      }
      _meanDEta->fill(sumDEta/pairs);
      const double sd = std::sqrt(std::max(0., phiM2/pairs));
      _sigmaDPhi->fill(_pairNormalized ? sd/std::sqrt(double(pairs)) : sd);
    }

    void finalize() {
      if (_rows.is_open()) _rows.close();
      normalize({_ntrk, _st, _meanEta, _meanDEta, _sigmaDPhi}, 1., true);
    }

  private:
    Histo1DPtr _ntrk, _st, _meanEta, _meanDEta, _sigmaDPhi;
    CounterPtr _generated, _selected, _withPairs, _mpiVertices, _withMPI;
    bool _saveTracks = true;
    bool _pairNormalized = false;
    std::ofstream _rows;
  };

  RIVET_DECLARE_PLUGIN(QCD_INSTANTON_ATLAS_FIG1);
}
