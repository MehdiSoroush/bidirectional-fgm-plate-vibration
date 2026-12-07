"""Deck geometry, mock ODB export and recorded displacement regression tests.

Mock ODB tests exercise the selection and data contract, not Abaqus execution.
"""
import importlib.util
from pathlib import Path
from types import SimpleNamespace as Obj
import csv
import numpy as np
import pytest

ROOT=Path(__file__).resolve().parents[1]

def load_module(name,path):
    spec=importlib.util.spec_from_file_location(name,ROOT/path)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

gen=load_module("deck","abaqus/generate_abaqus2021.py")
export=load_module("export","abaqus/export_u3_abaqus2021.py")
compare=load_module("compare","scripts/compare_fem.py")


@pytest.mark.parametrize("a,b,n,h",[(np.nan,1,3,.04),(1,np.inf,3,.04),
    (-1,1,3,.04),(1,1,True,.04),(1,1,3.5,.04),(1,1,1,.04),
    (1,1,3,np.nan),(1,1,3,0)])
def test_invalid_deck_parameters(tmp_path,a,b,n,h):
    path=tmp_path/"invalid.inp"
    with pytest.raises(ValueError):
        gen.make(a,b,n,h,str(path))
    assert not path.exists()


def test_deck_geometry_and_centroid_properties(tmp_path):
    n=3
    path=tmp_path/"plate.inp"
    gen.make(1,5,n,.04,str(path))
    lines=path.read_text().splitlines()
    start=lines.index("*Node")+1
    end=lines.index("*Element, type=S4R")
    nodes={int(row[0]):np.array(row[1:],dtype=float)
           for row in (line.split(",") for line in lines[start:end])}
    assert len(nodes)==16
    assert np.allclose(nodes[1],[0,0,0])
    assert np.allclose(nodes[16],[.8,.8,0])
    edge_start=lines.index("*Nset, nset=EDGE")
    cells=[list(map(int,line.split(","))) for line in lines[end+1:edge_start]]
    assert len(cells)==9
    edge_end=next(i for i in range(edge_start+1,len(lines)) if lines[i].startswith("*"))
    edge={int(x) for line in lines[edge_start+1:edge_end] for x in line.split(",")}
    assert edge=={i for i,xyz in nodes.items() if any(np.isclose(xyz[j],k) for j in (0,1) for k in (0,.8))}
    for eid,*labels in cells:
        pts=np.array([nodes[k] for k in labels])
        assert len(set(labels))==4
        area=np.cross(pts[1]-pts[0],pts[3]-pts[0])[2]
        assert area==pytest.approx(.8**2/n**2)
        x,y,_=pts.mean(axis=0)
        vc=(x/.8)*(y/.8)**5
        i=lines.index("*Material, name=MAT%d"%eid)
        E,nu=map(float,lines[i+2].split(","))
        assert E==pytest.approx(70e9+310e9*vc,rel=1e-10)
        assert nu==.3
        assert float(lines[i+4])==pytest.approx(2700+1100*vc,rel=1e-10)
        assert lines[i+5]=="*Shell Section, elset=E%d, material=MAT%d"%(eid,eid)
        assert float(lines[i+6])==.04
    i=lines.index("*Boundary")
    assert lines[i+1:i+4]==["EDGE, 3, 3","1, 1, 2","4, 2, 2"]


def fake_odb():
    name="PLATE"
    instance=Obj(name=name,nodes=[Obj(label=1,coordinates=(0,0,0)),
                                  Obj(label=2,coordinates=(.4,.4,0))])
    values=[Obj(instance=instance,nodeLabel=2,precision="DOUBLE_PRECISION",dataDouble=(0,0,.7)),
            Obj(instance=instance,nodeLabel=1,data=(0,0,0))]
    frame=Obj(mode=2,fieldOutputs={"U":Obj(values=values)})
    odb=Obj(steps={"FREQUENCY":Obj(frames=[frame])},rootAssembly=Obj(instances={name:instance}))
    return odb,frame,values


def test_complete_sorted_double_precision_export(tmp_path):
    odb,frame,values=fake_odb()
    rows=export.collect_mode(odb,2)
    assert rows==[("PLATE",1,0.,0.,0.,0.),("PLATE",2,.4,.4,0.,.7)]
    path=tmp_path/"mode.csv"
    export.write_csv(str(path),rows)
    with path.open(newline="") as f:
        data=list(csv.DictReader(f))
    assert [int(r["node"]) for r in data]==[1,2]
    assert float(data[1]["u3"])==.7


@pytest.mark.parametrize("mode",[0,-1,True,2.0])
def test_invalid_mode_identifier(mode):
    odb,_,_=fake_odb()
    with pytest.raises(ValueError):
        export.collect_mode(odb,mode)


def test_step_and_instance_selection():
    odb,frame,values=fake_odb()
    odb.steps["STATIC"]=Obj(frames=[])
    odb.rootAssembly.instances["OTHER"]=Obj(nodes=[])
    with pytest.raises(ValueError,match="step"):
        export.collect_mode(odb,2)
    with pytest.raises(ValueError,match="instance"):
        export.collect_mode(odb,2,step_name="FREQUENCY")
    assert len(export.collect_mode(odb,2,"FREQUENCY","PLATE"))==2


@pytest.mark.parametrize("defect",["missing","duplicate","unknown","nan","zero","ambiguous","missing_field"])
def test_invalid_odb_displacement_field(defect):
    odb,frame,values=fake_odb()
    if defect=="missing": values.pop()
    elif defect=="duplicate": values.append(values[0])
    elif defect=="unknown": values[0].nodeLabel=99
    elif defect=="nan": values[0].dataDouble=(0,0,float("nan"))
    elif defect=="zero": values[0].dataDouble=(0,0,0)
    elif defect=="ambiguous": odb.steps["FREQUENCY"].frames.append(frame)
    elif defect=="missing_field": frame.fieldOutputs={}
    with pytest.raises((ValueError,RuntimeError)):
        export.collect_mode(odb,2)


def test_all_five_recorded_benchmarks():
    rows=compare.benchmark_rows()
    assert len(rows)==5
    assert [r["nodes"] for r in rows]==[1681,1681,6561,1681,6561]
    assert [r["recorded_abaqus_hz"] for r in rows]==[576.98,391.20,390.86,323.58,305.71]
    for row in rows:
        assert row["normalized_edge_u3_max"]<=1e-7
        assert row["full_ritz_mac"]>0.999
        assert row["full_ritz_mac"]>=row["single_sine_mac"]-1e-8
        assert row["abaqus_minus_ritz_pct"]<0
        assert row["full_ritz_residual_pct"]==pytest.approx(100*np.sqrt(max(0,1-row["full_ritz_mac"])),abs=1e-7)


def test_grid_rejects_missing_and_nonplanar_data(tmp_path):
    p=tmp_path/"mode.csv"
    lines=["instance,node,x,y,z,u3"]
    for j in range(3):
        for i in range(3):
            lines.append("P,%d,%g,%g,0,%g"%(3*j+i+1,i*.4,j*.4,1 if i==j==1 else 0))
    p.write_text("\n".join(lines))
    assert compare.validate_grid(p,2)==0
    p.write_text("\n".join(lines[:-1]))
    with pytest.raises(ValueError,match="number"):
        compare.validate_grid(p,2)
    lines[1]="P,1,0,0,0.01,0"
    p.write_text("\n".join(lines))
    with pytest.raises(ValueError,match="planar"):
        compare.validate_grid(p,2)
