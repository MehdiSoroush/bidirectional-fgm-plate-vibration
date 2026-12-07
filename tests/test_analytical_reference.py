"""Independent algebraic and energy-integral checks."""
import csv
from pathlib import Path
import numpy as np
import pytest
from scipy.integrate import dblquad
from fgm_plate.analytical_reference import sine_reference, dimensionless_coordinate_coefficients
from fgm_plate.analytical_single_mode import source_coefficients
from fgm_plate.material import Plate
from fgm_plate.nonlinear_membrane import spatial_nonlinear_coefficients
from fgm_plate.nonlinear import DuffingModel, exact_free_angular_frequency

ROOT=Path(__file__).resolve().parents[1]
with (ROOT/"data/reference/nonlinear_source_coefficients.csv").open(newline="") as f:
    CASES=list(csv.DictReader(f))


@pytest.mark.parametrize("row",CASES,ids=lambda r:r["case"])
def test_closed_form_source_algebra(row):
    alpha,beta,slender,aspect=[float(row[k]) for k in ("alpha","beta","slenderness","aspect_ratio")]
    h=.04
    vc=1/((1+alpha)*(1+beta))
    r=sine_reference(slender*h,aspect*slender*h,h,70e9+310e9*vc,2700+1100*vc,.3)
    source=source_coefficients(alpha,beta,slenderness=slender,aspect_ratio=aspect)
    assert r.linear_coefficient==pytest.approx(source.p,rel=1e-13)
    assert r.cubic_coefficient==pytest.approx(source.q,rel=1e-13)
    assert r.linear_coefficient==pytest.approx(float(row["source_P"]),rel=3e-6)
    assert r.cubic_coefficient==pytest.approx(float(row["source_Q"]),rel=3e-6)


@pytest.mark.parametrize("m,n",[(1,1),(1,3),(2,1),(3,2)])
def test_uniform_pressure_virtual_work(m,n):
    a,b,h,rho=.8,.6,.04,3800.
    r=sine_reference(a,b,h,380e9,rho,.3,m,n)
    kx,ky=m*np.pi/a,n*np.pi/b
    def phi(y,x): return np.sin(kx*x)*np.sin(ky*y)
    load=dblquad(phi,0,a,lambda x:0,lambda x:b)[0]
    def kinetic(y,x):
        return rho*h*(phi(y,x)**2+h*h/12*((kx*np.cos(kx*x)*np.sin(ky*y))**2+
               (ky*np.sin(kx*x)*np.cos(ky*y))**2))
    mass=dblquad(kinetic,0,a,lambda x:0,lambda x:b)[0]
    assert r.modal_mass==pytest.approx(mass,rel=1e-12)
    assert r.uniform_pressure_gain==pytest.approx(load/mass,abs=1e-12)


def test_rotary_inertia_discrepancy():
    args=(.8,.8,.04,380e9,3800.,.3)
    s=sine_reference(*args)
    x=sine_reference(*args,rotary="x-only")
    no=sine_reference(*args,rotary="none")
    assert 100*(x.linear_coefficient/s.linear_coefficient-1)==pytest.approx(.20519484337)
    assert (np.sqrt(x.linear_coefficient)-np.sqrt(s.linear_coefficient))/(2*np.pi)==pytest.approx(.6080527408)
    assert no.uniform_pressure_gain==pytest.approx(16/(np.pi**2*3800*.04))
    assert s.uniform_pressure_gain==pytest.approx(.01062170772959)
    assert s.cubic_to_linear_ratio==pytest.approx(822.65625)


def test_coordinate_transform_preserves_ode():
    p,q,F,h=6.88208e6,5.66158e9,5e6,.04
    pd,qd,Fd=dimensionless_coordinate_coefficients(p,q,F,h)
    dim=DuffingModel(p,q,F,1500)
    scaled=DuffingModel(pd,qd,Fd,1500)
    t,x,v=dim.integrate(t_end=.008,q0=.02,num=401)
    _,r,rd=scaled.integrate(t_end=.008,q0=.02/h,num=401)
    np.testing.assert_allclose(x,h*r,rtol=1e-7,atol=1e-9)
    np.testing.assert_allclose(v,h*rd,rtol=1e-7,atol=1e-6)


@pytest.mark.parametrize("a,b",[(.8,.8),(.8,.6)])
def test_homogeneous_unrelaxed_membrane_energy(a,b):
    plate=Plate(a=a,b=b)
    r=spatial_nonlinear_coefficients(0,0,plate=plate,inplane_terms=3,quadrature=32)
    kx,ky=np.pi/a,np.pi/b
    C0=plate.E_c*plate.h*a*b/(256*(1-plate.nu**2))*(9*(kx**4+ky**4)+2*kx*kx*ky*ky)
    ref=sine_reference(a,b,plate.h,plate.E_c,plate.rho_c,plate.nu,rotary="none")
    assert r.membrane_unrelaxed==pytest.approx(C0,rel=1e-12)
    assert r.transverse_mass==pytest.approx(ref.modal_mass,rel=1e-12)
    assert r.bending_stiffness==pytest.approx(ref.bending_stiffness,rel=1e-12)
    assert r.uniform_pressure_gain==pytest.approx(ref.uniform_pressure_gain,rel=1e-12)
    assert r.cubic_coefficient==pytest.approx(2*r.membrane_relaxed/r.transverse_mass)


def test_normalized_period_for_fixed_geometry():
    for alpha,beta in [(0,0),(1,0),(1,1),(5,5)]:
        c=source_coefficients(alpha,beta)
        value=exact_free_angular_frequency(c.p,c.q,.02)/np.sqrt(c.p)
        assert value==pytest.approx(exact_free_angular_frequency(1,822.65625,.02),rel=1e-12)
