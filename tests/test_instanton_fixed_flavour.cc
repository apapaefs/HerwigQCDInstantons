#include "../InstantonFixedFlavour.h"

#include <cmath>
#include <iostream>
#include <limits>

namespace model = Herwig::InstantonFixedFlavour;

bool close(double value, double reference, double tolerance = 0.01) {
  return std::abs(value / reference - 1.0) <= tolerance;
}

int main() {
  const double infinity = std::numeric_limits<double>::infinity();
  for (double mass : {std::nextafter(model::minMassGeV, 0.0),
                      std::nextafter(model::maxMassGeV, infinity), infinity,
                      -infinity, std::numeric_limits<double>::quiet_NaN()}) {
    if (model::activeFlavours(mass) != 0 || model::evaluate(4, mass).crossSectionPb != 0)
      return 1;
  }
  if (model::evaluate(2, 20).crossSectionPb != 0 || model::evaluate(6, 20).crossSectionPb != 0)
    return 1;
  if (model::activeFlavours(model::minMassGeV) != 3 ||
      model::activeFlavours(model::maxMassGeV) != 5)
    return 1;

  // At the 22.9 GeV KKS node the gluon mean is 5.44. The generator
  // returns the squared scale, so the divisor must also be squared.
  model::Point node{};
  node.meanGluons = 5.44;
  if (!close(std::sqrt(node.massOverMeanNgScale2(22.9 * 22.9)), 4.209558823529411, 1.e-12))
    return 1;
  for (double mean : {0.0, -1.0, infinity, std::numeric_limits<double>::quiet_NaN()}) {
    node.meanGluons = mean;
    if (node.massOverMeanNgScale2(400.0) != 400.0) return 1;
  }

  // Fixed-nf reference values from the direct KKS saddle. The 3F and 4F
  // low-mass entries are also recorded in partonic_rates.csv.
  struct Example {
    unsigned nf;
    double mass, sigma, q, gluons, alpha;
  };
  const Example examples[] = {
    {3, 10.0,    2.230738937e10, 0.9457811646, 4.537341295, 0.4325319652},
    {3, 10.7,    1.653872576e10, 0.9909574951, 4.639948764, 0.4203793177},
    {4, 10.7,    4.917513980e9,  0.9910964784, 4.587252046, 0.4157460870},
    {4, 50.0,    5.229382882e5,  3.198474670,  6.752032666, 0.2525749925},
    {5, 100.0,   809.3581821,    5.6787808469, 7.549176380, 0.2133068717},
    {5, 2895.5,  3.69868135e-10, 106.3066650,  11.80536682, 0.1210253242}
  };
  for (const Example &e : examples) {
    const auto p = model::evaluate(e.nf, e.mass);
    if (!close(p.crossSectionPb, e.sigma) || !close(p.inverseRadiusGeV, e.q, 0.001) ||
        !close(p.meanGluons, e.gluons, 0.001) || !close(p.alphaS, e.alpha, 0.001)) {
      std::cerr << "Wrong fixed-flavour result for nf=" << e.nf << ", M=" << e.mass << '\n';
      return 1;
    }
  }

  // A sharp opening changes the entire active-flavour-rate branch. Check the
  // last representable mass below each boundary and the boundary itself.
  const double boundaries[] = {model::charmThresholdMassGeV, model::bottomThresholdMassGeV};
  const double matchingScales[] = {model::charmMatchGeV, model::bottomMatchGeV};
  const double rateRatios[] = {0.29446, 0.23753};
  for (unsigned i = 0; i < 2; ++i) {
    const double edge = boundaries[i];
    const double below = std::nextafter(edge, 0.0);
    if (model::activeFlavours(below) != 3 + i || model::activeFlavours(edge) != 4 + i ||
        model::activeFlavours(std::nextafter(edge, infinity)) != 4 + i)
      return 1;
    const auto low = model::evaluate(model::activeFlavours(below), below);
    const auto high = model::evaluate(model::activeFlavours(edge), edge);
    if (!close(low.inverseRadiusGeV, matchingScales[i], 0.001) ||
        !close(high.crossSectionPb / low.crossSectionPb, rateRatios[i]))
      return 1;
  }
  return 0;
}
