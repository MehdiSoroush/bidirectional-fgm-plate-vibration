"""Check coordinate-ordered plotting and sign/scale normalization."""
import importlib.util
from pathlib import Path
import numpy as np
import pytest
from fgm_plate import Plate, solve

ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location("make_figures",ROOT/"scripts/make_figures.py")
fig=importlib.util.module_from_spec(spec)
spec.loader.exec_module(fig)


def test_structured_field_independent_of_row_order():
    p=Plate()
    x,y=np.meshgrid(np.linspace(0,p.a,3),np.linspace(0,p.b,3))
    u=np.arange(9)
    order=np.array([4,8,2,7,0,3,6,1,5])
    np.testing.assert_array_equal(fig.structured_field(x.ravel()[order],y.ravel()[order],u[order],2),u.reshape(3,3))
    with pytest.raises(ValueError):
        fig.structured_field(x.ravel()[:-1],y.ravel()[:-1],u[:-1],2)


def test_normalized_fields_fit_sign_and_scale():
    p=Plate()
    r=solve(0,0,nmax=1,quadrature=12,plate=p)
    x,y=np.meshgrid(np.linspace(0,p.a,5),np.linspace(0,p.b,5))
    u=-1e100*np.sin(np.pi*x.ravel()/p.a)*np.sin(np.pi*y.ravel()/p.b)
    a,b=fig.normalized_fields(x.ravel(),y.ravel(),u,r)
    assert a.max()==pytest.approx(1.0)
    np.testing.assert_allclose(a,b,atol=1e-12)
