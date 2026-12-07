"""Build the report using the original PDF figures and qualified tracked PNGs.

Requires Pandoc, XeLaTeX, TeX Gyre/Latin Modern fonts and PyMuPDF.
The archived PDF is retained byte-for-byte. The selected figures are extracted
by their page and image indices (zero-based), without modifying the pixels.
"""
import argparse
import hashlib
from pathlib import Path
import subprocess
import fitz

ROOT=Path(__file__).resolve().parents[1]
DOCS=ROOT/"docs"
ARCHIVE=DOCS/"archive/FGM_Independent_Technical_Research_Report_2026-10.pdf"
FIGURES={"resonance":(5,0),"forced":(5,1),"gradation":(6,0),
         "sine_mac":(13,0),"centerline11":(14,1),"centerline15":(15,1),
         "coefficients":(16,0)}

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=DOCS/"FGM_Independent_Technical_Research_Report.pdf")
    args=parser.parse_args()
    raw=ARCHIVE.read_bytes()
    blob=hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()
    assert blob=="b2f1088ef1dca89535b971140dd941c0c1eb2537"
    folder=DOCS/"historical_figures"
    folder.mkdir(exist_ok=True)
    with fitz.open(ARCHIVE) as pdf:
        assert len(pdf)==23
        for name,(page,index) in FIGURES.items():
            items=pdf[page].get_image_info(xrefs=True)
            xref=items[index]["xref"]
            assert xref>0
            pix=fitz.Pixmap(pdf,xref)
            if pix.n-pix.alpha>3:
                pix=fitz.Pixmap(fitz.csRGB,pix)
            pix.save(folder/(name+".png"))
    output=args.output.resolve()
    output.parent.mkdir(parents=True,exist_ok=True)
    subprocess.run(["pandoc","TECHNICAL_REPORT.md","--from=markdown+tex_math_dollars+implicit_figures",
        "--pdf-engine=xelatex","--standalone","--toc","--number-sections",
        "--include-in-header=report_header.tex","--lua-filter=report_layout.lua",
        "-V","documentclass=article","-V","papersize=a4",
        "-V","geometry:top=24mm,bottom=23mm,left=22mm,right=22mm",
        "-V","fontsize=11pt","-V","mainfont=TeX Gyre Pagella",
        "-V","sansfont=TeX Gyre Heros","-V","mathfont=Latin Modern Math",
        "-V","monofont=Latin Modern Mono","-V","colorlinks=true","-V","linkcolor=teal",
        "-V","urlcolor=teal","-V","linestretch=1.06","-o",str(output)],cwd=DOCS,check=True)

if __name__=="__main__":
    main()
