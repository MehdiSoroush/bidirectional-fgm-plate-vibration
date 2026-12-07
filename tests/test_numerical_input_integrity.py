"""Regression coverage for numerical input and modal-evaluation safeguards."""
import numpy as np
import pytest

from fgm_plate import Plate, ceramic_fraction, solve, evaluate_shape, mac, compare_to_ritz
from fgm_plate.ritz import matrices
from fgm_plate.modal import shape_residual
from fgm_plate.analytical_single_mode import AnalyticalMaterial, source_coefficients
from fgm_plate.nonlinear import DuffingModel, leading_order_free_frequency, exact_free_angular_frequency
from fgm_plate.nonlinear_membrane import spatial_nonlinear_coefficients


@pytest.mark.parametrize("name", ["a","b","h","E_c","E_m","rho_c","rho_m","nu"])
@pytest.mark.parametrize("value", [np.nan, np.inf, -np.inf])
def test_nonfinite_plate(name, value):
    with pytest.raises(ValueError):
        Plate(**{name:value})


@pytest.mark.parametrize("name", ["e_ceramic","e_metal","rho_ceramic","rho_metal","thickness","nu"])
def test_nonfinite_analytical_material(name):
    with pytest.raises(ValueError):
        AnalyticalMaterial(**{name:np.nan})


@pytest.mark.parametrize("function", [
    lambda a,b: ceramic_fraction(.4,.4,a,b),
    lambda a,b: matrices(a,b,nmax=1,quadrature=8),
    source_coefficients,
    lambda a,b: spatial_nonlinear_coefficients(a,b,inplane_terms=1,quadrature=8),
])
@pytest.mark.parametrize("a,b", [(np.nan,1),(1,np.inf),(-1,1)])
def test_invalid_gradation(function,a,b):
    with pytest.raises(ValueError):
        function(a,b)


@pytest.mark.parametrize("a,b", [(np.nan,.3),(.3,np.inf),(-1e-8,.4)])
def test_invalid_coordinates(a,b):
    with pytest.raises(ValueError):
        ceramic_fraction(a,b,.5,.5)


def test_boundary_roundoff_is_bounded():
    p=Plate()
    assert ceramic_fraction(-1e-13,p.b,.5,.5,p) == 0
    assert ceramic_fraction(p.a+1e-13,p.b+1e-13,.5,.5,p) == 1
    assert ceramic_fraction(0,0,0,0,p) == 1


@pytest.mark.parametrize("kwargs", [
    {"nmax":True}, {"nmax":2.5}, {"quadrature":4.5}, {"quadrature":True},
    {"nmax":5,"quadrature":4},
])
def test_ritz_basis_and_quadrature_validation(kwargs):
    with pytest.raises(ValueError):
        matrices(1,1,**kwargs)


@pytest.mark.parametrize("kwargs", [
    {"inplane_terms":True}, {"transverse_terms":2.5}, {"quadrature":8.5},
    {"inplane_terms":9,"quadrature":8},
    {"mode_shape":"ritz","transverse_terms":9,"quadrature":8},
])
def test_membrane_basis_and_quadrature_validation(kwargs):
    with pytest.raises(ValueError):
        spatial_nonlinear_coefficients(1,1,**kwargs)


def test_numpy_integer_basis_sizes():
    r=solve(0,0,nmax=np.int64(2),quadrature=np.int64(8))
    assert r.frequency_hz > 0
    assert spatial_nonlinear_coefficients(0,0,inplane_terms=np.int64(1),quadrature=np.int64(8)).cubic_coefficient > 0


def test_custom_geometry_retained_for_shape_and_comparison(tmp_path):
    p=Plate(a=1.2,b=.6)
    r=solve(0,0,nmax=2,quadrature=16,plate=p)
    x=np.array([0.,.3,.6,.9,1.2])
    y=np.array([.3,.3,.3,.3,.3])
    shape=evaluate_shape(r,x,y)
    sine=np.sin(np.pi*x/p.a)
    assert mac(shape,sine) == pytest.approx(1.0)
    assert abs(shape[-1]) < 1e-12*np.max(abs(shape))
    path=tmp_path/"mode.csv"
    path.write_text("instance,node,x,y,u3\n"+"\n".join(
        f"PLATE,{i},{xx},{yy},{u}" for i,(xx,yy,u) in enumerate(zip(x,y,sine),1)))
    stats=compare_to_ritz(path,r)
    assert stats["full_ritz_mac"] == pytest.approx(1.0)
    assert stats["single_sine_mac"] == pytest.approx(1.0)
    with pytest.raises(ValueError,match="geometry"):
        evaluate_shape(r,.2,.3,Plate())
    with pytest.raises(ValueError,match="outside"):
        evaluate_shape(r,1.3,.3)


@pytest.mark.parametrize("scale", [1e-250, 1e250])
def test_modal_metrics_scale_invariant(scale):
    u=scale*np.array([1.,2.,3.])
    v=-scale*np.array([3.,1.,2.])
    expected=121/196
    assert mac(u,v) == pytest.approx(expected)
    assert shape_residual(u,v) == pytest.approx(np.sqrt(1-expected))


@pytest.mark.parametrize("u,v", [
    ([],[]), ([0,0],[1,2]), ([1,2],[1]), ([np.nan,1],[1,2]), ([1,2],[np.inf,0])
])
def test_invalid_mode_vectors(u,v):
    for metric in (mac,shape_residual):
        with pytest.raises(ValueError):
            metric(u,v)


@pytest.mark.parametrize("kwargs", [{"m":True},{"n":1.5},{"m":np.inf},
    {"slenderness":np.nan},{"aspect_ratio":np.inf}])
def test_invalid_source_parameters(kwargs):
    with pytest.raises(ValueError):
        source_coefficients(1,1,**kwargs)


@pytest.mark.parametrize("kwargs", [
    {"p":np.nan},{"q":np.inf},{"forcing_amplitude":np.nan},{"forcing_frequency":np.inf}
])
def test_invalid_oscillator_coefficients(kwargs):
    params=dict(p=4.,q=2.)
    params.update(kwargs)
    with pytest.raises(ValueError):
        DuffingModel(**params)


@pytest.mark.parametrize("kwargs", [
    {"t_end":np.nan},{"q0":np.inf},{"v0":np.nan},{"num":True},{"num":2.5},
    {"rtol":0},{"atol":np.inf}
])
def test_invalid_oscillator_history_inputs(kwargs):
    with pytest.raises(ValueError):
        DuffingModel(4.,2.).integrate(**kwargs)


@pytest.mark.parametrize("values", [(np.nan,1,.1),(1,np.inf,.1),(1,1,np.nan)])
def test_invalid_nonlinear_frequency_inputs(values):
    for function in (leading_order_free_frequency,exact_free_angular_frequency):
        with pytest.raises(ValueError):
            function(*values)
