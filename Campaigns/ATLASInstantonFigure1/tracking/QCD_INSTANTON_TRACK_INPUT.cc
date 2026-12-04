#include "Rivet/Analysis.hh"
#include "Rivet/Projections/ChargedFinalState.hh"

#include <charconv>
#include <fstream>
#include <string>

namespace Rivet {
  class QCD_INSTANTON_TRACK_INPUT : public Analysis {
  public:
    RIVET_DEFAULT_ANALYSIS_CTOR(QCD_INSTANTON_TRACK_INPUT);

    void init() {
      declare(ChargedFinalState(Cuts::pT > 50*MeV && Cuts::abseta < 2.7), "charged");
      book(_generated, "generated");
      _out.exceptions(std::ios::failbit | std::ios::badbit);
      _out.open("tracking-input.tsv");
      _out << "event\tweight\tntrk\tpt_GeV eta phi_rad d0_mm z0_sintheta_mm pid (per track)\n";
    }

    void analyze(const Event& event) {
      _generated->fill();
      const auto& tracks = apply<ChargedFinalState>(event, "charged").particles();
      _line.clear();
      _line += std::to_string(event.genEvent()->event_number()) + '\t';
      append(event.weights()[0], 17);
      _line += '\t' + std::to_string(tracks.size()) + '\t';
      for (const auto& p : tracks) {
        const Vector3 d = p.closestApproach();
        append(p.pT()/GeV); _line += ' ';
        append(p.eta()); _line += ' ';
        append(p.phi()); _line += ' ';
        append(d.perp()/mm); _line += ' ';
        append(d.z()*std::sin(p.theta())/mm); _line += ' ';
        _line += std::to_string(p.pid()) + ' ';
      }
      _line += '\n';
      _out << _line;
    }

    // Sherpa requests intermediate Rivet snapshots; the handler owns this
    // stream until destruction and can resume event processing after finalize.
    void finalize() { if (_out.is_open()) _out.flush(); }

  private:
    void append(double x, int precision=12) {
      char digits[48];
      const auto written = std::to_chars(digits, digits+sizeof(digits), x,
                                         std::chars_format::general, precision);
      if (written.ec != std::errc()) throw Error("Track coordinate conversion failed");
      _line.append(digits, written.ptr);
    }
    std::ofstream _out;
    std::string _line;
    CounterPtr _generated;
  };
  RIVET_DECLARE_PLUGIN(QCD_INSTANTON_TRACK_INPUT);
}
