"""Material and geometry definitions for the in-plane graded plate.

All dimensions and properties use SI units. The material law is an
assumed rule-of-mixtures model, not a measured microstructure model.
"""
from dataclasses import dataclass
from numbers import Integral
import numpy as np


def _positive_integer(value, name, minimum=1):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Integral) or value < minimum:
        raise ValueError(f'{name} must be an integer >= {minimum}')


def _finite_gradation(alpha, beta):
    if not np.isfinite(alpha) or not np.isfinite(beta) or alpha < 0 or beta < 0:
        raise ValueError('Gradation exponents must be finite and nonnegative')


@dataclass(frozen=True)
class Plate:
    a: float = 0.8
    b: float = 0.8
    h: float = 0.04
    nu: float = 0.30
    E_c: float = 380e9
    E_m: float = 70e9
    rho_c: float = 3800.0
    rho_m: float = 2700.0

    def __post_init__(self):
        if any(not np.isfinite(v) or v <= 0 for v in
               (self.a, self.b, self.h, self.E_c, self.E_m, self.rho_c, self.rho_m)):
            raise ValueError('Lengths and material properties must be finite and positive')
        if not (-1.0 < self.nu < 0.5):
            raise ValueError('Invalid isotropic Poisson ratio')


def _normalized_coordinates(x, y, plate):
    """Validate the plate domain; clip dimensionless boundary roundoff only."""
    x, y = np.broadcast_arrays(np.asarray(x, dtype=float), np.asarray(y, dtype=float))
    if not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError('Coordinates must be finite')
    if np.any((x < -1e-12*plate.a) | (x > plate.a*(1+1e-12))) or np.any((y < -1e-12*plate.b) | (y > plate.b*(1+1e-12))):
        raise ValueError('Coordinates outside the plate')
    return np.clip(x/plate.a, 0.0, 1.0), np.clip(y/plate.b, 0.0, 1.0)


def ceramic_fraction(x, y, alpha, beta, plate=Plate()):
    """V_c = (x/a)^alpha (y/b)^beta; alpha=beta=0 is all ceramic."""
    _finite_gradation(alpha, beta)
    X, Y = _normalized_coordinates(x, y, plate)
    return X**alpha * Y**beta


def properties(x, y, alpha, beta, plate=Plate()):
    vc = ceramic_fraction(x, y, alpha, beta, plate)
    E = plate.E_m + (plate.E_c - plate.E_m) * vc
    rho = plate.rho_m + (plate.rho_c - plate.rho_m) * vc
    return E, rho
