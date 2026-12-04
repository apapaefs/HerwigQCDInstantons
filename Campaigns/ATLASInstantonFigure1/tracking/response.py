"""Fast ATLAS track response for the Figure 1 comparison. See MODEL.md."""

import numpy as np


# ATL-PHYS-PUB-2015-051, Fig. 1(b), digitized Tight Primary markers.
PT_TIGHT = np.array([.45, .55, .65, .75, .85, .95, 1.05, 1.15, 1.25,
                     1.35, 1.45, 1.75, 2.25, 2.75, 3.25, 3.75, 4.50])
EFF_PT_TIGHT = np.array([.72482, .78322, .79246, .79847, .80305, .80729,
                         .81121, .81455, .81736, .81988, .82214, .82725,
                         .83457, .83975, .84378, .84761, .85229])
# |eta|-symmetrized values from Fig. 1(a), equal-width signed-eta bins.
ETA_CENTERS = np.arange(13) * .2
EFF_ETA = np.array([.86262, .86582, .86516, .86133, .85354, .84119, .81918,
                    .78630, .75235, .70965, .70233, .70923, .62734])
MEAN_EFF_ETA = (EFF_ETA[0] + 2 * EFF_ETA[1:].sum()) / 25

# Shape of the dedicated low-pT tracking turn-on, arXiv:1606.01133, Fig. 3(a).
# Match its last soft knot to the first Tight Primary knot.
PT_SOFT = [.125, .1625, .1875, .2125, .2375, .2625, .2875, .325, .375]
EFF_PT_SOFT = np.array([.2755, .6218, .6854, .7181, .7402, .7548, .7615,
                        .7617, .7693])
PT_KNOTS = np.concatenate((PT_SOFT, PT_TIGHT))
EFF_PT = np.concatenate((EFF_PT_SOFT * EFF_PT_TIGHT[0] / EFF_PT_SOFT[-1], EFF_PT_TIGHT))


def tracking_efficiency(pt, eta):
    """Single primary-track probability from factorized truth-pT and eta curves."""
    pt = np.asarray(pt)
    abs_eta = np.abs(eta)
    pt_eff = np.interp(pt, PT_KNOTS, EFF_PT)
    eta_eff = np.interp(abs_eta, ETA_CENTERS, EFF_ETA)
    return np.where((pt >= .1) & (abs_eta < 2.7),
                    np.clip(pt_eff * eta_eff / MEAN_EFF_ETA, 0., 1.), 0.)


def _eta_fraction(eta):
    # Centers of the two |eta| intervals in ATLAS, arXiv:0901.0512, Table 3.
    return np.clip((np.abs(eta) - .375) / 1.25, 0., 1.)


def _width(pt, eta_fraction, central, forward):
    """Interpolate the intrinsic and scattering coefficients, then add in quadrature."""
    intrinsic = central[0] + eta_fraction * (forward[0] - central[0])
    scattering = central[0] * central[1] + eta_fraction * (
        forward[0] * forward[1] - central[0] * central[1])
    return np.hypot(intrinsic, scattering / pt)


def apply_response(pt, eta, phi, rng):
    """Return an efficiency mask and smeared pT [GeV], eta and phi [rad] in input order."""
    pt, eta, phi = np.broadcast_arrays(pt, eta, phi)
    keep = rng.random(pt.shape) < tracking_efficiency(pt, eta)
    fraction = _eta_fraction(eta)
    sigma_curv = _width(pt, fraction, (.00034, 44.), (.00041, 80.))
    sigma_phi = _width(pt, fraction, (.000070, 39.), (.000092, 49.))
    sigma_cot = _width(pt, fraction, (.0007, 5.), (.0012, 10.))
    inverse_pt = 1. / pt + rng.normal(size=pt.shape) * sigma_curv
    reco_pt = 1. / np.maximum(np.abs(inverse_pt), np.finfo(float).tiny)
    reco_phi = (phi + rng.normal(size=pt.shape) * sigma_phi + np.pi) % (2*np.pi) - np.pi
    reco_eta = np.arcsinh(np.sinh(eta) + rng.normal(size=pt.shape) * sigma_cot)
    return keep, reco_pt, reco_eta, reco_phi


def smear_impact(pt, eta, d0, z0sin, rng):
    """Return smeared d0 and z0 sin(theta) in mm for subsequent absolute cuts."""
    pt, eta, d0, z0sin = np.broadcast_arrays(pt, eta, d0, z0sin)
    fraction = _eta_fraction(eta)
    sigma_d0 = _width(pt, fraction, (.010, 14.), (.012, 20.))
    sigma_z = _width(pt, fraction, (.091, 2.3), (.071, 3.7))
    return (d0 + rng.normal(size=pt.shape) * sigma_d0,
            z0sin + rng.normal(size=pt.shape) * sigma_z)
