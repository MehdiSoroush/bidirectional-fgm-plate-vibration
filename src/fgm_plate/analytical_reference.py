"""Independent algebraic checks for the area-averaged single-sine reduction.

The cubic coefficient is an algebraic simplification of the transcribed
Airy coefficients, not an independent derivation of their boundary conditions.
Uniform-pressure projection follows virtual work for unit-amplitude sine modes.
"""
from dataclasses import dataclass
from math import pi, isfinite
from numbers import Integral


@dataclass(frozen=True)
class SineReference:
    rotary_factor: float
    modal_mass: float
    bending_stiffness: float
    linear_coefficient: float
    cubic_to_linear_ratio: float
    uniform_pressure_gain: float

    @property
    def cubic_coefficient(self):
        return self.linear_coefficient * self.cubic_to_linear_ratio


def sine_reference(a, b, h, E, rho, nu, m=1, n=1, *, rotary="symmetric"):
    """Reference for w=q sin(m*pi*x/a) sin(n*pi*y/b), q in metres.

    The material properties are constant (or supplied area averages).
    Rotary choices are symmetric, x-only (historical comparison), and none.
    The cubic ratio checks the transcribed source coefficient algebra only.
    """
    if any(not isfinite(v) or v <= 0 for v in (a,b,h,E,rho)):
        raise ValueError("Require finite positive geometry and material properties")
    if not isfinite(nu) or not -1 < nu < .5:
        raise ValueError("Invalid Poisson ratio")
    if any(isinstance(v,bool) or not isinstance(v,Integral) or v<1 for v in (m,n)):
        raise ValueError("Require positive integer mode indices")
    kx,ky=m*pi/a,n*pi/b
    k2=kx*kx+ky*ky
    if rotary=="symmetric":
        factor=1+h*h*k2/12
    elif rotary=="x-only":
        factor=1+h*h*kx*kx/12
    elif rotary=="none":
        factor=1.0
    else:
        raise ValueError("Unknown rotary inertia convention")
    mass=rho*h*a*b*factor/4
    bending=E*h**3*a*b*k2*k2/(48*(1-nu**2))
    # Cancel common area, modulus, density and rotary-inertia terms in Q/P.
    x4,y4=kx**4,ky**4
    ratio=(12/h**2)*((x4+y4+2*nu*kx*kx*ky*ky)/8
                         +(1-nu**2)*(x4+y4)/16)/(k2*k2)
    load=a*b*(1-(-1)**m)*(1-(-1)**n)/(m*n*pi*pi)
    result=SineReference(factor,mass,bending,bending/mass,ratio,load/mass)
    if not all(isfinite(v) for v in vars(result).values()):
        raise FloatingPointError("Nonfinite sine reference")
    return result


def dimensionless_coordinate_coefficients(p, q, forcing, h):
    """Transform dimensional q(t)=h*r(t), leaving time in seconds."""
    if not all(isfinite(v) for v in (p,q,forcing,h)) or p<=0 or q<0 or h<=0:
        raise ValueError("Invalid dimensional coefficients or thickness")
    return p, q*h*h, forcing/h
