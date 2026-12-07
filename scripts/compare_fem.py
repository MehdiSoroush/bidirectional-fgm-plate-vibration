"""Evaluate the recorded Abaqus U3 datasets and linear Ritz benchmarks.

Frequencies identified as Abaqus results are read from the recorded reference
tables, not extracted from displacement amplitudes or newly solved by Abaqus.
"""
import argparse
import csv
from pathlib import Path
import numpy as np
from fgm_plate import Plate, solve, compare_to_ritz, load_u3

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/'data'/'abaqus_u3'
REFERENCE = ROOT/'data'/'reference'
CASES = [(0,0,40,'mode_00_n40.csv'),(1,1,40,'mode_11_n40.csv'),
         (1,1,80,'mode_11_n80.csv'),(1,5,40,'mode_15_n40.csv'),
         (5,5,80,'mode_55_n80.csv')]


def recorded_frequencies():
    values = {}
    def store(key, value):
        if not np.isfinite(value) or value <= 0:
            raise ValueError('Invalid recorded frequency')
        if key in values and values[key] != value:
            raise ValueError('Conflicting recorded frequencies: %s' % (key,))
        values[key] = value
    with (REFERENCE/'ritz_fem_comparison.csv').open(newline='') as f:
        for row in csv.DictReader(f):
            store((float(row['alpha']),float(row['beta']),40),
                  float(row['abaqus_s4r_40x40_hz']))
    with (REFERENCE/'homogeneous_mesh.csv').open(newline='') as f:
        for row in csv.DictReader(f):
            store((0.,0.,int(row['mesh_n'])),float(row['frequency_hz']))
    with (REFERENCE/'graded_mesh.csv').open(newline='') as f:
        for row in csv.DictReader(f):
            store((float(row['alpha']),float(row['beta']),int(row['mesh_n'])),
                  float(row['frequency_hz']))
    return values


def validate_grid(path, n, plate=Plate()):
    """Check completeness, planarity, grid coordinates and edge restraint."""
    x,y,u = load_u3(path)
    if len(x) != (n+1)**2:
        raise ValueError('Unexpected number of nodes: %s' % path)
    ix = np.rint(x*n/plate.a).astype(int)
    iy = np.rint(y*n/plate.b).astype(int)
    if (np.any(ix < 0) or np.any(ix > n) or np.any(iy < 0) or np.any(iy > n)
        or not np.allclose(x,ix*plate.a/n,rtol=0,atol=1e-7*plate.a)
        or not np.allclose(y,iy*plate.b/n,rtol=0,atol=1e-7*plate.b)
        or len(set(zip(ix,iy))) != (n+1)**2):
        raise ValueError('Incomplete or inconsistent structured mesh: %s' % path)
    with path.open(newline='',encoding='utf-8-sig') as f:
        z=np.array([float(row['z']) for row in csv.DictReader(f)])
    if len(z) != len(x) or not np.isfinite(z).all() or np.max(abs(z)) > 1e-7*max(plate.a,plate.b):
        raise ValueError('Recorded mesh is not planar: %s' % path)
    scale=np.max(np.abs(u))
    if not np.isfinite(scale) or scale == 0:
        raise ValueError('Zero or invalid displacement scale: %s' % path)
    edge=(ix==0)|(ix==n)|(iy==0)|(iy==n)
    edge_ratio=float(np.max(np.abs(u[edge]))/scale)
    if edge_ratio > 1e-7:
        raise ValueError('Nonzero normalized edge displacement: %s' % path)
    return edge_ratio


def benchmark_rows():
    recorded=recorded_frequencies()
    solved={}
    rows=[]
    for alpha,beta,n,filename in CASES:
        path=DATA/filename
        edge_ratio=validate_grid(path,n)
        key=(alpha,beta)
        if key not in solved:
            solved[key]=solve(alpha,beta,nmax=10,quadrature=48)
        result=solved[key]
        stats=compare_to_ritz(path,result)
        abaqus=recorded[(alpha,beta,n)]
        rows.append(dict(alpha=alpha,beta=beta,mesh_n=n,dataset=filename,
                         nodes=stats['nodes'],ritz_hz=result.frequency_hz,
                         recorded_abaqus_hz=abaqus,
                         abaqus_minus_ritz_pct=100*(abaqus/result.frequency_hz-1),
                         single_sine_mac=stats['single_sine_mac'],
                         full_ritz_mac=stats['full_ritz_mac'],
                         single_sine_residual_pct=100*stats['single_sine_residual'],
                         full_ritz_residual_pct=100*stats['full_ritz_residual'],
                         normalized_edge_u3_max=edge_ratio))
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=None,
                        help='Optional CSV export of all recorded benchmark comparisons')
    args=parser.parse_args()
    rows=benchmark_rows()
    for r in rows:
        print('(%g,%g), mesh=%dx%d, nodes=%d; Ritz=%.8f Hz; recorded Abaqus=%.2f Hz; difference=%.6f%%; sine MAC=%.10f; full MAC=%.10f; residual=%.6f%%; edge=%.3g' %
              (r['alpha'],r['beta'],r['mesh_n'],r['mesh_n'],r['nodes'],
               r['ritz_hz'],r['recorded_abaqus_hz'],r['abaqus_minus_ritz_pct'],
               r['single_sine_mac'],r['full_ritz_mac'],r['full_ritz_residual_pct'],
               r['normalized_edge_u3_max']))
    if args.output is not None:
        args.output.parent.mkdir(parents=True,exist_ok=True)
        with args.output.open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


if __name__ == '__main__':
    main()
