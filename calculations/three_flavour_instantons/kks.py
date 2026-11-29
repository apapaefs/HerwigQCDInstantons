"""Fixed-flavour on-shell gg instanton rate at the KKS saddle.

Implements Khoze, Krauss & Schott, arXiv:1911.09726v3, Eqs. (2.8)–(2.19),
(2.32)–(2.44), (2.52)–(2.58). All active flavours supply a zero-mode pair.
The one-loop coupling has fixed nf on each branch. The three- and five-flavour
branches match the four-flavour coupling at 1.27 and 4.18 GeV, respectively,
unless matching_scale_gev is specified. Each fixed-nf curve extends through
the mass range without applying heavy-flavour production cuts.
"""
from dataclasses import dataclass
from math import exp, isfinite, log, pi, sqrt

import numpy as np
from scipy.optimize import least_squares
from scipy.special import hyp2f1


INVERSE_GEV2_TO_PB = 0.3893793721e9
CHARM_MATCH_GEV = 1.27
BOTTOM_MATCH_GEV = 4.18
# Run the first KKS table entry, alpha_s(0.99 GeV)=0.416, to 1 GeV.
ALPHA4_1GEV = 1 / (1 / 0.416 + (25 / 3) * log(1 / 0.99) / (2 * pi))


@dataclass(frozen=True)
class SaddlePoint:
    energy_gev: float
    nf: int
    sigma_pb: float
    inverse_rho_gev: float
    alpha_s: float
    mean_ng: float
    u: float
    chi: float
    log_prefactor: float
    exponent: float


def valley_action(chi):
    """Dimensionless I–anti-I valley action at rho = rhobar (complex-safe)."""
    z = (2 + chi**2 + chi * np.sqrt(4 + chi**2)) / 2
    zi = 1 / z
    return (3 * (6 * z**2 - 14) / (z - zi)**2 - 17
            - 3 * np.log(z) * ((z - 5 * zi) * (z + zi)**2 / (z - zi)**3 - 1))


def first_derivative(chi):
    return valley_action(chi + 1e-25j).imag / 1e-25


def evaluate(energy_gev, nf, *, alpha4_1gev=ALPHA4_1GEV, matching_scale_gev=None):
    """Solve for a stationary point at fixed partonic energy, then evaluate Eq. 54."""
    if nf not in (3, 4, 5):
        raise ValueError("This calculation supports three, four or five active flavours")
    if matching_scale_gev is None:
        matching_scale_gev = BOTTOM_MATCH_GEV if nf == 5 else CHARM_MATCH_GEV
    if not all(isfinite(v) and v > 0 for v in (energy_gev, alpha4_1gev, matching_scale_gev)):
        raise ValueError("The energy, reference coupling and matching scale must be positive and finite")
    b0 = 11 - 2 * nf / 3
    b4 = 11 - 8 / 3
    k_match = 4 * pi / alpha4_1gev + 2 * b4 * log(matching_scale_gev)
    if nf != 4 and k_match <= 0:
        raise ValueError("Flavour matching requires a positive four-flavour coupling")
    k_energy = k_match + 2 * b0 * log(energy_gev / matching_scale_gev)
    if k_energy <= 0:
        raise ValueError("Energy is below the one-loop Landau pole")

    def equations(coords):
        log_u, chi = coords
        u = exp(log_u)
        k = k_energy - 2 * b0 * log_u
        rho_tilde = u / k
        s = valley_action(chi)
        # Equations 37 and 38, equivalent to the two derivatives of Eq. 32.
        return [rho_tilde - first_derivative(chi),
                chi - rho_tilde * (2 * log_u + 1)
                - 2 * b0 / u * (rho_tilde**2 * log_u - s)]

    max_log_u = k_energy / (2 * b0) - 1e-5
    if max_log_u <= 0:
        raise ValueError("No positive-coupling domain with E*rho > 1")
    initial = [min(log(12), 0.8 * max_log_u), 1.5]
    solution = least_squares(equations, initial, bounds=([0, 0.3], [max_log_u, 5]),
                             xtol=1e-13, ftol=1e-13, gtol=1e-13)
    if not solution.success or np.max(np.abs(solution.fun)) > 1e-9:
        raise ValueError(f"Could not resolve the physical saddle at {energy_gev:g} GeV, nf={nf}")
    log_u, chi = solution.x
    u = exp(log_u)
    k = k_energy - 2 * b0 * log_u
    s = valley_action(chi)
    s1 = first_derivative(chi)
    h = 1e-4
    s2 = (first_derivative(chi + h) - first_derivative(chi - h)) / (2 * h)
    rho_tilde = u / k
    exponent = k * (rho_tilde * chi - s - rho_tilde**2 * log_u)
    mean_ng = rho_tilde * u * log_u / 2
    z = (2 + chi**2 + chi * sqrt(4 + chi**2)) / 2
    omega = 3 * pi / (8 * z**1.5) * hyp2f1(1.5, 1.5, 4, 1 - z**-2)
    log_kappa = log(0.0025) + 0.291746 * nf

    # Eq. 54, including kappa^2, the fermion determinant and fluctuations.
    # Eq. 40 gives k=u/S'; Eq. 55 prints an extra 2 in the denominator.
    # Substitution of Eq. 40 in Eq. 54 reproduces Eq. 56.
    log_prefactor = (2 * log_kappa + log(2 * sqrt(6) / 3) + 6.5 * log(pi)
                     + 8.5 * log(k / 2) + 5.5 * log(chi) + 3 * log_u + 2 * nf * log(omega)
                     - 3.5 * log(2 + chi**2) - 5.5 * log(s1)
                     - 0.5 * log(4 + chi**2 + 2 * chi * s1 * log_u)
                     - 0.5 * log(1 - 2 * s2 * log_u))
    sigma_pb = INVERSE_GEV2_TO_PB * exp(log_prefactor + exponent) / energy_gev**2
    return SaddlePoint(energy_gev, nf, sigma_pb, energy_gev / u, 4 * pi / k, mean_ng,
                       u, chi, log_prefactor, exponent)


if __name__ == "__main__":
    # Print the initializer of the C++ table in InstantonFixedFlavour.h.
    from argparse import ArgumentParser

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--cpp-table", action="store_true", required=True,
                        help="write the fixed-flavour interpolation nodes to standard output")
    parser.parse_args()
    for nf in (3, 4, 5):
        print(f"    {{ // Nf = {nf}")
        for energy in np.geomspace(10, 2895.5, 65):
            point = evaluate(energy, nf)
            print(f"      {{{log(point.sigma_pb): .12f}, {log(point.inverse_rho_gev): .12f}}},")
        print("    },")
