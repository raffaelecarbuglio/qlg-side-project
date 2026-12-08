"""One-cell reference in the normalized cyclic probes of Dona and Frisoni.

Run as python -m benchmarks.df_onecell with OMP/BLAS thread counts set.
Use a fresh data folder for each rho convention and gamma (booster caches).
"""
from argparse import ArgumentParser
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from benchmarks.df_sums_check import cyclic_control
from benchmarks.check_fivecell import layout, spin_assignments, evaluate
from benchmarks.refinement import BasisMaps
from benchmarks.fivecell_homogeneous import D, kron, local, nbr, paper_orders
from qlg.backend import NativeBackend


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('library', type=Path)
    parser.add_argument('tables', type=Path)
    parser.add_argument('--gamma', type=float, default=0.1)
    parser.add_argument('--dl', type=int, nargs='+', default=[0, 8, 9, 10])
    parser.add_argument('--control', action='store_true', help='also compute K=1/2 in the published cyclic routing at the requested cutoffs')
    args = parser.parse_args()
    Q = np.array((D*kron(*(local(order,nbr(i)) for i,order in enumerate(paper_orders())))*D.inv())[:,[0,31]].T, float)
    with TemporaryDirectory() as work:
        for f in args.tables.iterdir():
            if f.suffix in ('.3j','.6j'):
                (Path(work)/f.name).symlink_to(f.resolve())
        with NativeBackend(args.library,work,args.gamma,1,200,0) as backend:
            maps = BasisMaps(backend)
            for L in args.dl:
                g=layout(five=False)
                rows=spin_assignments(g,0)
                raw={(1,)*10:backend.vertex((1,)*10,L)}
                w=np.array(evaluate(maps,g,rows,raw,{})['entries'])
                y=Q@w
                print(json.dumps(dict(gamma=args.gamma,L=L,five=False,
                      channels=y.tolist(),ratio=y[1]/y[0])),flush=True)
                if args.control:
                    y=cyclic_control(backend,L)
                    print(json.dumps(dict(gamma=args.gamma,L=L,five=True,K=0.5,
                          channels=y.tolist(),ratio=y[1]/y[0])),flush=True)


if __name__ == '__main__':
    main()
