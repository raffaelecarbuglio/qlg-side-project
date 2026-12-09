"""Audit the two archived K=3/2 runs, without loading the EPRL backend."""
import json
from collections import Counter
from itertools import combinations
from pathlib import Path
import numpy as np
from .fivecell_homogeneous import D, kron, local, nbr, paper_orders


def count_interfaces():
    # Complete grid of twice-spins. Check a singlet via overlapping ranges
    # of intermediate pair spins instead of the production maximum-spin test.
    grid = np.indices((4,)*10, dtype=np.int8).reshape(10, -1)
    edges = list(combinations(range(5), 2))
    triangles = list(combinations(range(5), 3))
    allowed = []
    for tri in triangles:
        a, b, c = grid[[edges.index(e) for e in combinations(tri, 2)]]
        allowed.append([np.packbits((((a+b-c-d) % 2) == 0) &
                        (np.maximum(abs(a-b), abs(c-d)) <= np.minimum(a+b, c+d)))
                        for d in range(4)])
    def mask(ctx):
        return np.bitwise_and.reduce([row[d] for row, d in zip(allowed, ctx)])
    outer = grid[:, np.unpackbits(mask([1]*10)).astype(bool)]
    # The first daughter omits vertex 4 and contains the first centre 5.
    contexts = Counter()
    for js in outer.T:
        ctx = tuple(int(js[edges.index(t[:2])]) if t[-1] == 5 else 1
                    for t in combinations((0,1,2,3,5), 3))
        contexts[ctx] += 1
    counts = {c: int(np.unpackbits(mask(c)).sum()) for c in contexts}
    return counts, sum(contexts.values()), sum(n*counts[c] for c,n in contexts.items())


def main():
    directory = Path(__file__).parent / 'results'
    counts, outer, total = count_interfaces()
    print('interfaces, outer, inner, joint:', len(counts), outer, sum(counts.values()), total)
    probes = np.array((D*kron(*(local(order,nbr(i)) for i,order in
                      enumerate(paper_orders())))*D.inv())[:,[0,31]], np.longdouble)
    rows, shapes = [], []
    for L in (4,8):
        data = json.loads((directory / f'ninecell-k3-l{L}.json').read_text())
        r, = data['runs']
        assert (r['K'],r['L'],data['selected_child'],data['gamma']) == (1.5,L,0,.1)
        assert (r['contexts'],r['outer_assignments'],r['inner_assignments_after_reuse'],
                r['assignments']) == (len(counts),outer,sum(counts.values()),total)
        if 'context_timings' in r:
            times = r['context_timings']
            assert len(times) == len(counts)
            assert {tuple(t['context']): t['assignments'] for t in times} == counts
            print('reused blocks:', sum(t['reused'] for t in times))
        vectors, ratios = [], []
        for name in ('one','five','nine'):
            v = r['levels'][name]
            w = np.asarray(v['entries'],np.longdouble)
            assert w.shape == (32,) and np.isfinite(w).all()
            pair = w @ probes
            np.testing.assert_allclose(pair,v['channels'],rtol=2e-13,atol=0)
            ratio = float(pair[1]/pair[0])
            np.testing.assert_allclose(ratio,v['ratio'],rtol=2e-13,atol=0)
            vectors.append(w/np.linalg.norm(w))
            ratios.append(ratio)
        x,y,z = ratios
        f,g = vectors[1:]
        # Residual after fitting one overall real scale to the five-cell vector.
        residual = float(np.linalg.norm(g - (g@f)*f))
        row = [x,y,z,100*(abs(y/x)-1),100*(abs(z/y)-1),100*residual]
        print('L, R1, R5, R9, shift15 %, shift59 %, residual %:',L,*row)
        rows.append(row)
        shapes.append(vectors)
    for name,x,y in zip(('one','five','nine'), *shapes):
        print(name, 'L=4 to 8 residual %:',float(100*np.linalg.norm(y-(x@y)*x)))
    print('shift59 difference (percentage points):',rows[1][4]-rows[0][4])


if __name__ == '__main__':
    main()
