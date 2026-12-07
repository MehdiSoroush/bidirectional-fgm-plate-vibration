"""Qualify regenerated results against immutable recorded inputs and baseline.

Comparison criteria address numerical reproducibility, not physical accuracy.
Figure differences are reported for visual qualification, not automatically
accepted as equivalent. Recorded Abaqus values are never regenerated.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
from PIL import Image

RTOL=1e-8
ATOL=1e-12
FIGURES={"frequency_vs_gradation","homogeneous_mesh_convergence",
         "thickness_comparison","mac_enrichment","mode_shape_11","mode_shape_15",
         "nonlinear_transient_reconstruction","nonlinear_free_frequency",
         "nonlinear_spatial_gradation","nonlinear_inplane_convergence"}
TABLES={"ritz_frequencies.csv","abaqus_modal_comparison.csv",
        "nonlinear_transient_histories.csv","nonlinear_free_frequency.csv",
        "nonlinear_inplane_convergence.csv"}
EXPECTED=TABLES|{f"figures/{s}.{ext}" for s in FIGURES for ext in ("png","svg")}
SPATIAL="data/reference/spatial_nonlinear_immovable.csv"
TEXT={"dataset"}


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def inventory(root):
    return {p.relative_to(root).as_posix():p for p in root.rglob("*") if p.is_file()}


def rows(p):
    with p.open(newline="",encoding="utf-8-sig") as f:
        reader=csv.reader(f)
        header=next(reader)
        if not header or len(header)!=len(set(header)):
            raise ValueError(f"{p}: invalid header")
        data=[]
        for line in reader:
            if len(line)!=len(header):
                raise ValueError(f"{p}: invalid row length")
            r={k:(v if k in TEXT else float(v)) for k,v in zip(header,line)}
            if any(not np.isfinite(v) for v in r.values() if not isinstance(v,str)):
                raise ValueError(f"{p}: nonfinite value")
            data.append(r)
    if not data:
        raise ValueError(f"{p}: empty data")
    return header,data


def compare_csv(a,b,*,absolute_by_column=None):
    absolute_by_column=absolute_by_column or {}
    ha,ra=rows(a); hb,rb=rows(b)
    if ha!=hb or len(ra)!=len(rb):
        raise ValueError(f"CSV schema/row mismatch: {a.name}")
    maxima={}; flags=[]
    for i,(x,y) in enumerate(zip(ra,rb)):
        for k in ha:
            u,v=x[k],y[k]
            if k in TEXT:
                ok=u==v
            else:
                delta=abs(u-v)
                maxima[k]=max(maxima.get(k,0),delta)
                ok=delta<=absolute_by_column.get(k,ATOL)+RTOL*max(abs(u),abs(v))
            if not ok: flags.append({"row":i,"column":k,"reference":u,"candidate":v})
    return {"rows":len(ra),"max_absolute_difference":maxima,"flags":flags}


def validate_new(root):
    from fgm_plate.analytical_single_mode import source_coefficients
    from fgm_plate.nonlinear import DuffingModel, exact_free_angular_frequency
    _,a=rows(root/"results/abaqus_modal_comparison.csv")
    assert len(a)==5
    assert [r["nodes"] for r in a]==[1681,1681,6561,1681,6561]
    assert [r["recorded_abaqus_hz"] for r in a]==[576.98,391.20,390.86,323.58,305.71]
    for r in a:
        assert r["normalized_edge_u3_max"]<=1e-7
        for key in ("single_sine","full_ritz"):
            mac=r[key+"_mac"]; residual=r[key+"_residual_pct"]/100
            assert 0<=mac<=1 and abs(residual**2-(1-mac))<=1e-10
        assert r["full_ritz_mac"]>.999
        assert abs(r["abaqus_minus_ritz_pct"]-100*(r["recorded_abaqus_hz"]/r["ritz_hz"]-1))<1e-10
    _,h=rows(root/"results/nonlinear_transient_histories.csv")
    t=np.array([r["time_s"] for r in h])
    np.testing.assert_allclose(t,np.linspace(0,.03,6001),rtol=0,atol=1e-15)
    peaks={}
    for name,alpha,beta in [("s00",0,0),("s10",1,0),("s11",1,1)]:
        c=source_coefficients(alpha,beta)
        q=np.array([r[name+"_q_m"] for r in h])
        v=np.array([r[name+"_velocity_m_per_s"] for r in h])
        assert q[0]==.02 and v[0]==0
        # Independently integrate the same ODE at tighter tolerance.
        _,qq,vv=DuffingModel(c.p,c.q,5e6,1500).integrate(
            t_end=.03,q0=.02,v0=0,num=6001,rtol=1e-12,atol=1e-13)
        np.testing.assert_allclose(q,qq,rtol=2e-6,atol=2e-8)
        np.testing.assert_allclose(v,vv,rtol=2e-6,atol=1e-4)
        peaks[name]={"sampled_peak_m":float(np.max(abs(q))),"peak_over_h":float(np.max(abs(q))/.04),
                     "max_tighter_integration_displacement_difference_m":float(np.max(abs(q-qq))),
                     "max_tighter_integration_velocity_difference_m_per_s":float(np.max(abs(v-vv)))}
    _,f=rows(root/"results/nonlinear_free_frequency.csv")
    amp=np.array([r["amplitude_m"] for r in f]); freq=np.array([r["normalized_angular_frequency"] for r in f])
    np.testing.assert_allclose(amp,np.linspace(0,.02,81),rtol=0,atol=1e-15)
    assert abs(freq[0]-1)<1e-12 and np.all(np.diff(freq)>0)
    c=source_coefficients(0,0)
    np.testing.assert_allclose(freq,[exact_free_angular_frequency(c.p,c.q,a)/np.sqrt(c.p) for a in amp],rtol=1e-10)
    _,g=rows(root/"results/nonlinear_inplane_convergence.csv")
    assert [r["inplane_terms"] for r in g]==list(range(1,9))
    C=np.array([r["C_N_per_m3"] for r in g])
    assert np.all(C>0) and np.all(np.diff(C)<=1e-9*C[0])
    for r in g:
        assert abs(r["energy_relaxation_fraction"]-(1-r["C_N_per_m3"]/r["C0_N_per_m3"]))<1e-10
    _,s=rows(root/SPATIAL)
    assert len(s)==6
    match=next(r for r in s if (r["alpha"],r["beta"])==(1,1))
    assert np.isclose(g[-1]["Q_m_minus2_s_minus2"],match["Q_m_minus2_s_minus2"],rtol=RTOL)
    for r in s:
        assert np.isclose(r["frequency_hz"],np.sqrt(r["P_s_minus2"])/(2*np.pi),rtol=RTOL)
        assert np.isclose(r["Q_over_P_m_minus2"],r["Q_m_minus2_s_minus2"]/r["P_s_minus2"],rtol=RTOL)
    return {"modal_cases":a,"transient_peaks":peaks,"free_frequency_ratio_at_20mm":float(freq[-1]),
            "inplane_Q_initial":g[0]["Q_m_minus2_s_minus2"],"inplane_Q_final":g[-1]["Q_m_minus2_s_minus2"]}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("published","control","candidate","report"):
        parser.add_argument("--"+name,type=Path,required=True)
    args=parser.parse_args()
    p,b,c=args.published,args.control,args.candidate
    out=inventory(c/"results")
    assert set(out)==EXPECTED, {"missing":sorted(EXPECTED-set(out)),"unexpected":sorted(set(out)-EXPECTED)}
    # All source data other than the generated spatial table are immutable.
    pi=inventory(p/"data"); ci=inventory(c/"data")
    assert set(pi)==set(ci)
    immutable={k:sha(v) for k,v in pi.items() if k!="reference/spatial_nonlinear_immovable.csv"}
    assert all(sha(ci[k])==v for k,v in immutable.items())
    comparisons={}
    for name,x,y in [("published_vs_control",p,b),("control_vs_candidate",b,c)]:
        comparisons[name]={}
        for path in ("results/ritz_frequencies.csv",SPATIAL):
            result=compare_csv(x/path,y/path)
            comparisons[name][path]=result
            assert not result["flags"], (name,path,result["flags"])
    details=[]
    for name,path in sorted(out.items()):
        item={"path":name,"sha256":sha(path)}
        if name.endswith(".csv"):
            header,data=rows(path); item["rows"]=len(data)
        elif name.endswith(".png"):
            with Image.open(path) as im:
                im.load()
                item["shape"]=list(im.size)
                assert min(im.size)>100
                if (p/"results"/name).exists():
                    with Image.open(p/"results"/name) as old:
                        item["published_shape"]=list(old.size)
                        if old.size==im.size:
                            a=np.asarray(old.convert("RGBA")); z=np.asarray(im.convert("RGBA"))
                            item["changed_pixels"]=int(np.count_nonzero(np.any(a!=z,axis=2)))
        else:
            assert ET.parse(path).getroot().tag.endswith("svg")
        if (p/"results"/name).is_file():
            item["published_sha256"]=sha(p/"results"/name)
            item["status"]="byte_identical" if item["sha256"]==item["published_sha256"] else ("numeric_compared" if name.endswith(".csv") else "visual_review_required")
        else:
            item["status"]="new_output"
        details.append(item)
    checked=validate_new(c)
    report={"relative_tolerance":RTOL,"absolute_tolerance":ATOL,"immutable_input_sha256":immutable,
            "spatial_sha256":sha(c/SPATIAL),"comparisons":comparisons,"outputs":details,"new_dataset_checks":checked}
    args.report.parent.mkdir(parents=True,exist_ok=True)
    args.report.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(json.dumps({"immutable_inputs":len(immutable),"result_files":len(details),"numeric_flags":0,
                      "statuses":{s:sum(r["status"]==s for r in details) for s in sorted({r["status"] for r in details})},
                      "new_dataset_checks":checked},indent=2,allow_nan=False))


if __name__=="__main__":
    main()
