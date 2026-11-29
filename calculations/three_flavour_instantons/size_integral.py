"""On-shell gg instanton rate with the two sizes integrated independently.

Uses Khoze, Milne and Spannowsky, arXiv:2010.02287, Eqs. (23)-(42).
The time separation uses the imaginary steepest-descent contour. Optional
size weights are applied to the integrand before any integration.
"""
import json
from dataclasses import dataclass
from decimal import Decimal, localcontext
from functools import lru_cache
from math import exp, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
from scipy.special import hyp2f1, roots_legendre

from kks import ALPHA4_1GEV, BOTTOM_MATCH_GEV, CHARM_MATCH_GEV, INVERSE_GEV2_TO_PB


with Path(__file__).with_name("lattice_size_fit.json").open(encoding="utf-8") as fit_file:
    LATTICE_FIT = json.load(fit_file)

HBARC = 0.1973269804  # GeV fm
M_OMEGA = LATTICE_FIT["m_omega_GeV"]
GEV2_TO_MB = INVERSE_GEV2_TO_PB / 1.e9


def inverse_coupling(nf, scale):
    """4 pi / alpha at a scale in GeV, matched to the project coupling."""
    if nf not in (3, 4, 5):
        raise ValueError("Supported flavour counts are 3, 4 and 5")
    b0 = 11 - 2 * nf / 3
    match = BOTTOM_MATCH_GEV if nf == 5 else CHARM_MATCH_GEV
    k_match = 4 * pi / ALPHA4_1GEV + (50 / 3) * log(match)
    return k_match + 2 * b0 * np.log(scale / match)


def log_damping(rho, delayed=False):
    """Fig. 1 central fit divided by its own small-size power, rho in GeV^-1."""
    x = M_OMEGA * rho
    gaussian = LATTICE_FIT["gaussian_coefficient"] * x
    power = LATTICE_FIT["power_coefficient"] * x
    result = -gaussian**2 - np.log1p(power**LATTICE_FIT["power_exponent"])
    if delayed:
        # Same damping at and above the first measured bin centre. Its
        # departure from unity starts as x^4 instead of x^2 at small size.
        centre = LATTICE_FIT["first_bin_centre_momega_rho"]
        result *= 1 - (1 - np.minimum((x/centre)**2, 1.))**3
    return result


@lru_cache(maxsize=None)
def valley_factors(nf):
    """Spline the action and combined orientation/fermion logarithm in log z."""
    v = np.linspace(0., 60., 24001)
    t = np.exp(-2 * v)
    # Algebraically equivalent to their Eq. (21), stable at large separation.
    deficit = np.empty_like(v)
    large = v >= 0.05
    u = t[large]
    deficit[large] = (6*u*(1 + 3*u)/(1-u)**2
                      - 12*v[large]*u**2*(3+u)/(1-u)**3)
    deficit[0] = 1
    with localcontext() as ctx:
        ctx.prec = 45
        for i in np.flatnonzero((v > 0) & ~large):
            w = Decimal(str(v[i]))
            u = (-2*w).exp()
            deficit[i] = float(6*u*(1+3*u)/(1-u)**2 - 12*w*u**2*(3+u)/(1-u)**3)
    log_omega = log(3*pi/8) - 1.5*v + np.log(hyp2f1(1.5, 1.5, 4., -np.expm1(-2*v)))
    return CubicSpline(v, np.column_stack((1-deficit, 2*nf*log_omega - 3.5*np.log(deficit))))


@lru_cache(maxsize=None)
def nodes(order):
    return roots_legendre(order)


def quadrature(lo, hi, order):
    t, w = nodes(order)
    return lo + (hi-lo)*(t+1)/2, (hi-lo)*w/2


@dataclass(frozen=True)
class Domain:
    # s = |R_vec| / sqrt(rho*rhobar) runs to infinity under compactification.
    orders: tuple = (42, 34, 68)  # s, log(rho/rhobar), log y per interval
    log_ratio_max: float = 6.
    log_y_min: float = 0.
    log_y_max: float = 10.
    smooth_mueller_log: bool = False


@dataclass(frozen=True)
class Rate:
    sigma_mb: float
    mean_rho_fm: float
    mean_alpha: float
    r0: float
    curvature: float


class SizeIntegral:
    """A custom log_size_weight receives one radius in inverse GeV."""

    def __init__(self, mass, freeze=0., domain=Domain(), nf=3, k_at_1=None, delayed=False,
                 log_size_weight=None):
        if not np.isfinite(mass) or mass <= 0 or not np.isfinite(freeze) or freeze < 0:
            raise ValueError("Require positive finite mass and nonnegative finite freeze scale")
        self.mass = mass
        self.nf = nf
        self.valley = valley_factors(nf)
        ns, nx, ny = domain.orders
        b0 = 11 - 2*nf/3
        k_energy = (inverse_coupling(nf, mass) if k_at_1 is None
                    else k_at_1 + 2*b0*log(mass))
        high = domain.log_y_max if freeze else min(domain.log_y_max, k_energy/b0)
        bounds = [domain.log_y_min, high]
        if bounds[0] >= high or (freeze and k_energy - 2*b0*log(mass/freeze) <= 0):
            raise ValueError("Integration requires a positive coupling above its pole")
        if domain.log_y_min < 0 and not domain.smooth_mueller_log:
            raise ValueError("Below y=1 the hard logarithm needs an explicit continuation")
        if freeze:
            kink = 2*log(mass/freeze)
            if bounds[0] < kink < high:
                bounds.insert(1, kink)
        intervals = [quadrature(a, b, ny) for a, b in zip(bounds, bounds[1:])]
        ly, wy = (np.concatenate(parts) for parts in zip(*intervals))
        y = np.exp(ly)
        k = k_energy - b0*ly
        if freeze:
            k = np.maximum(k, k_energy - 2*b0*log(mass/freeze))
        self.k = k
        lx, wx = quadrature(0., domain.log_ratio_max, nx)
        t, wt = quadrature(0., 1., ns)
        s = t/(1-t)
        spatial_weight = s**2*wt/(1-t)**2
        self.inv_y = 1/y
        self.cosh_offset = (s[:, None]**2/2 + np.cosh(lx)[None, :])[:, :, None]
        scale = np.sqrt(y)[None, :]/mass
        rho = scale*np.exp(lx[:, None]/2)
        rhobar = scale*np.exp(-lx[:, None]/2)
        self.mean_radius = HBARC*(rho+rhobar)/2
        if log_size_weight is None:
            damping_log = log_damping(rho, delayed) + log_damping(rhobar, delayed)
        else:
            if delayed:
                raise ValueError("An explicit size weight defines its own onset")
            damping_log = log_size_weight(rho) + log_size_weight(rhobar)
        self.damping = np.exp(damping_log)
        hard_log = np.logaddexp(0., ly) if domain.smooth_mueller_log else ly
        mueller = np.cosh(lx)[:, None] * (y*hard_log/(2*k))
        # Symmetrize log x and include r^2 dr = y^(3/2) s^2 ds.
        self.base = (np.log(spatial_weight)[:, None, None]
                     + np.log(2*wx)[None, :, None] + np.log(wy)
                     + 1.5*ly + 10.5*np.log(k) - mueller)
        self.cache = {}

    def moments(self, r0):
        if r0 in self.cache:
            return self.cache[r0]
        v = np.arccosh(self.cosh_offset + (r0*r0/2)*self.inv_y)
        angular = self.valley(v)
        log_w = self.base + angular[..., 1] - self.k*angular[..., 0]
        shift = log_w.max()
        # Sum over the spatial separation first. Every remaining factor
        # depends only on the two radii, so both models use the same nodes.
        w = np.exp(log_w-shift).sum(axis=0)
        result = []
        for weights in (w, w*self.damping):
            total = weights.sum()
            result.append((log(total)+shift, (weights*self.mean_radius).sum()/total,
                           (weights*(4*pi/self.k)).sum()/total))
        self.cache[r0] = result
        return result

    def rates(self, curvature_step=0.08):
        # The imaginary Gaussian uses the real-axis minimum of r0 + log G.
        # A separate maximum near the origin has the opposite contour signature.
        probes = [0., 0.5, 1., 2., 3., 4.5, 6., 8., 10., 13., 16., 20., 25.,
                  32., 40., 52., 68., 88.]
        scan = np.array([[r + item[0] for item in self.moments(r)] for r in probes])
        kappa = 0.0025*exp(0.291746*self.nf)
        norm = kappa**2*pi**4/2**17*sqrt(pi/3)*GEV2_TO_MB/self.mass**2
        result = []
        for i in range(2):
            def action(r):
                return r + self.moments(r)[i][0]

            minima = np.flatnonzero((scan[1:-1, i] < scan[:-2, i])
                                    & (scan[1:-1, i] < scan[2:, i])) + 1
            if len(minima) != 1:
                raise ValueError(f"Found {len(minima)} time saddles at {self.mass:g} GeV, mode {i}")
            j = minima[0]
            fit = minimize_scalar(action, bounds=(probes[j-1], probes[j+1]), method="bounded",
                                  options={"xatol": 2.e-7})
            if not fit.success:
                raise RuntimeError(fit.message)
            r = fit.x
            h = curvature_step
            curv = (-action(r+2*h) + 16*action(r+h) - 30*action(r)
                    + 16*action(r-h) - action(r-2*h))/(12*h*h)
            if curv <= 0:
                raise ValueError("Time saddle has the wrong contour signature")
            log_g, radius, alpha = self.moments(r)[i]
            result.append(Rate(norm*exp(r+log_g)*sqrt(2*pi/curv), radius, alpha, r, curv))
        return tuple(result)
