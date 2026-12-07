"""Strict repeat comparison against the reviewed tracked output inventory."""
import argparse
import json
import re
from decimal import Decimal
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
from PIL import Image
from qualify_generated_results import EXPECTED, SPATIAL, inventory, sha, compare_csv


# Absolute floors for near-zero values in the adaptive oscillator histories.
# These are substantially tighter than the independently checked integration
# differences and do not apply to other numerical data.
HISTORY_ATOL={f"{case}_{field}":floor for case in ("s00","s10","s11")
              for field,floor in (("q_m",1e-10),("velocity_m_per_s",1e-6))}
SVG_PATH_ATOL=Decimal("0.000002")
NUMBER=re.compile(r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?")


def svg_coordinate_roundoff(old,new):
    """Require identical XML except sub-2-micro-point path coordinate drift."""
    a=list(ET.parse(old).getroot().iter())
    b=list(ET.parse(new).getroot().iter())
    if len(a)!=len(b):
        return False
    for x,y in zip(a,b):
        if (x.tag!=y.tag or (x.text or "").strip()!=(y.text or "").strip()
                or (x.tail or "").strip()!=(y.tail or "").strip()
                or len(x)!=len(y) or x.attrib.keys()!=y.attrib.keys()):
            return False
        for key,u in x.attrib.items():
            v=y.attrib[key]
            if u==v:
                continue
            if key!="d" or not x.tag.endswith("}path"):
                return False
            if NUMBER.sub("#",u)!=NUMBER.sub("#",v):
                return False
            nums=zip(NUMBER.findall(u),NUMBER.findall(v))
            if any(abs(Decimal(i)-Decimal(j))>SVG_PATH_ATOL for i,j in nums):
                return False
    return True


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("reference","candidate","report"):
        parser.add_argument("--"+name,type=Path,required=True)
    args=parser.parse_args()
    a,b=args.reference,args.candidate
    assert set(inventory(a/"results"))==set(inventory(b/"results"))==EXPECTED
    details=[]
    for name in sorted({"results/"+p for p in EXPECTED}|{SPATIAL}):
        old,new=a/name,b/name
        item={"path":name,"reference_sha256":sha(old),"candidate_sha256":sha(new)}
        if name.endswith(".csv"):
            c=compare_csv(old,new,absolute_by_column=HISTORY_ATOL if name=="results/nonlinear_transient_histories.csv" else None)
            item.update(c)
            item["status"]="numeric_review_required" if c["flags"] else ("byte_identical" if sha(old)==sha(new) else "within_criteria")
        elif sha(old)==sha(new):
            item["status"]="byte_identical"
        elif name.endswith(".png"):
            with Image.open(old) as i, Image.open(new) as j:
                x,y=np.asarray(i.convert("RGBA")),np.asarray(j.convert("RGBA"))
            item["reference_shape"]=list(x.shape)
            item["candidate_shape"]=list(y.shape)
            if x.shape==y.shape:
                item["changed_pixels"]=int(np.count_nonzero(np.any(x!=y,axis=2)))
                item["max_channel_difference"]=int(np.abs(x.astype(np.int16)-y.astype(np.int16)).max())
            item["status"]="pixel_identical" if item.get("changed_pixels")==0 else "visual_review_required"
        else:
            # SVG roundoff is accepted only with identical raster counterpart.
            png_old,png_new=old.with_suffix(".png"),new.with_suffix(".png")
            same_png=sha(png_old)==sha(png_new)
            item["status"]="svg_coordinate_roundoff" if same_png and svg_coordinate_roundoff(old,new) else "visual_review_required"
        details.append(item)
    counts={s:sum(e["status"]==s for e in details) for s in sorted({e["status"] for e in details})}
    args.report.write_text(json.dumps({"files":details,"counts":counts},indent=2,allow_nan=False)+"\n")
    print("Tracked output qualification:",counts)
    assert set(counts)<={"byte_identical","within_criteria","pixel_identical","svg_coordinate_roundoff"},counts


if __name__=="__main__":
    main()
