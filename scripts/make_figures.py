"""Generate linear benchmark figures from recorded data and Ritz solutions.

No new Abaqus solution is calculated. Nodal displacement fields are evaluated
on the recorded structured meshes, with scale and sign aligned by least squares.
"""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from fgm_plate import Plate, solve, evaluate_shape, load_u3, compare_to_ritz

matplotlib.rcParams['svg.hashsalt'] = 'fgm-linear'

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "reference"
OUTPUT = ROOT / "results" / "figures"


def rows(name):
    with (DATA / name).open(newline="") as file:
        return list(csv.DictReader(file))


def save(name):
    OUTPUT.mkdir(parents=True, exist_ok=True)
    plt.grid(alpha=0.20)
    plt.tight_layout()
    plt.savefig(OUTPUT / (name + ".png"), dpi=180)
    plt.savefig(OUTPUT / (name + ".svg"), metadata={"Date":None})
    plt.close()


CASES = [(0,0,40,"mode_00_n40.csv"), (1,1,40,"mode_11_n40.csv"),
         (1,1,80,"mode_11_n80.csv"), (1,5,40,"mode_15_n40.csv"),
         (5,5,80,"mode_55_n80.csv")]


def normalized_fields(x, y, u, result, plate=Plate()):
    """Return max-normalized recorded U3 and least-squares fitted Ritz U3."""
    u=np.asarray(u,dtype=float)
    v=evaluate_shape(result,x,y,plate)
    if u.shape != v.shape or not np.isfinite(u).all() or not np.isfinite(v).all():
        raise ValueError("Invalid modal arrays")
    su,sv=np.max(abs(u)),np.max(abs(v))
    if su==0 or sv==0:
        raise ValueError("Zero modal scale")
    u,v=u/su,v/sv
    # Positive dominant recorded displacement gives a consistent orientation.
    i=np.argmax(abs(u))
    u=u*np.sign(u[i])
    return u, v*(np.dot(u,v)/np.dot(v,v))


def structured_field(x,y,u,n,plate=Plate()):
    """Map rows by coordinates, rather than assuming a CSV ordering."""
    ix=np.rint(x*n/plate.a).astype(int)
    iy=np.rint(y*n/plate.b).astype(int)
    if (len(x)!=(n+1)**2 or len(set(zip(ix,iy)))!=(n+1)**2
        or np.any(ix<0) or np.any(ix>n) or np.any(iy<0) or np.any(iy>n)
        or not np.allclose(x,ix*plate.a/n,rtol=0,atol=1e-7*plate.a)
        or not np.allclose(y,iy*plate.b/n,rtol=0,atol=1e-7*plate.b)):
        raise ValueError("Invalid structured modal grid")
    grid=np.empty((n+1,n+1))
    grid[iy,ix]=u
    return grid


def modal_figures():
    records=[]
    solved={}
    plate=Plate()
    for alpha,beta,n,name in CASES:
        path=ROOT/"data"/"abaqus_u3"/name
        if (alpha,beta) not in solved:
            solved[alpha,beta]=solve(alpha,beta,nmax=10,quadrature=48,plate=plate)
        result=solved[alpha,beta]
        stats=compare_to_ritz(path,result,plate)
        records.append(stats)
        if (alpha,beta,n) not in [(1,1,40),(1,5,40)]:
            continue
        x,y,u=load_u3(path)
        u,v=normalized_fields(x,y,u,result,plate)
        a,b=structured_field(x,y,u,n,plate),structured_field(x,y,v,n,plate)
        fig,axes=plt.subplots(1,3,figsize=(11.5,4.2),layout="constrained")
        extent=[0,plate.a,0,plate.b]
        lo,hi=min(a.min(),b.min()),max(a.max(),b.max())
        for ax,z,title in zip(axes[:2],[a,b],["Recorded Abaqus U3","Fitted Ritz U3"]):
            im=ax.imshow(z,origin="lower",extent=extent,vmin=lo,vmax=hi,cmap="viridis")
            ax.set_title(title)
            ax.set(xlabel="x (m)",ylabel="y (m)",aspect="equal")
        fig.colorbar(im,ax=axes[:2],shrink=.75,label="Normalized displacement")
        error=a-b
        limit=max(np.max(abs(error)),1e-14)
        im=axes[2].imshow(error,origin="lower",extent=extent,vmin=-limit,vmax=limit,cmap="RdBu_r")
        axes[2].set(title="Recorded minus fitted",xlabel="x (m)",ylabel="y (m)",aspect="equal")
        fig.colorbar(im,ax=axes[2],shrink=.75,label="Normalized difference")
        fig.suptitle(f"First transverse mode: ({alpha},{beta}), {n} × {n} mesh")
        for ext in ("png","svg"):
            kwargs={"metadata":{"Date":None}} if ext=="svg" else {"dpi":180}
            fig.savefig(OUTPUT/f"mode_shape_{alpha}{beta}.{ext}",**kwargs)
        plt.close(fig)
    # Residuals are more discriminating than a truncated MAC axis.
    x=np.arange(len(records))
    fig,ax=plt.subplots(figsize=(8.5,4.8))
    ax.bar(x-.18,[100*r["single_sine_residual"] for r in records],width=.36,label="Single sine")
    ax.bar(x+.18,[100*r["full_ritz_residual"] for r in records],width=.36,label="10 × 10 Ritz")
    ax.set_xticks(x,[f"({a},{b})\n{n} × {n}" for a,b,n,_ in CASES])
    ax.set(ylabel="Relative best-fit residual (%)",title="Nodal U3 correlation across all recorded meshes")
    ax.legend(frameon=False)
    save("mac_enrichment")


def main():
    sweep = rows("symmetric_gradation_sweep.csv")
    p = [float(r["alpha"]) for r in sweep]
    f = [float(r["frequency_hz"]) for r in sweep]
    plt.figure(figsize=(8, 4.8))
    plt.plot(p, f, "o-", linewidth=2)
    plt.xlabel("Symmetric gradation exponent p")
    plt.ylabel("First transverse bending frequency (Hz)")
    plt.title("Recorded Abaqus S4R graded-plate sweep, 40 x 40")
    save("frequency_vs_gradation")

    mesh = rows("homogeneous_mesh.csv")
    n = [int(r["mesh_n"]) for r in mesh]
    frequencies = [float(r["frequency_hz"]) for r in mesh]
    plt.figure(figsize=(8, 4.8))
    plt.plot(n, frequencies, "o-", linewidth=2)
    plt.xlabel("Elements per plate edge")
    plt.ylabel("First transverse bending frequency (Hz)")
    plt.title("Recorded Abaqus mesh refinement: homogeneous ceramic")
    save("homogeneous_mesh_convergence")

    thickness = rows("thickness_study.csv")
    h = [1000 * float(r["thickness_m"]) for r in thickness]
    classical = [float(r["ritz_cpt_hz"]) for r in thickness]
    shell = [float(r["abaqus_s4r_hz"]) for r in thickness]
    plt.figure(figsize=(8, 4.8))
    plt.plot(h, classical, "o-", label="Classical Kirchhoff plate")
    plt.plot(h, shell, "s--", label="Recorded Abaqus S4R")
    plt.xlabel("Thickness (mm)")
    plt.ylabel("First transverse bending frequency (Hz)")
    plt.title("Thickness dependence of first bending frequency")
    plt.legend()
    save("thickness_comparison")
    modal_figures()


if __name__ == "__main__":
    main()
