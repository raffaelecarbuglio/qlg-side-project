"""Exact half-spin symmetry and observability test, independent of Wigner code."""
from itertools import product
from pathlib import Path
import json
import numpy as np
import sympy as s
from sympy import Matrix, diag, eye, kronecker_product as kron

V = range(5)
bits = list(product(range(2), repeat=5))
nbr = lambda t: [j for j in V if j != t]
# Coordinates in (A, 2B-A), A=[12][34]/2, B=[13][24]/2,
# with [ij] the antisymmetric tensor. Local metric diag(1,3).
outside = diag(-1, 1)
middle = Matrix([[1, 3], [1, -1]])/2
swaps = [outside, middle, outside]
D = diag(*(s.sqrt(3)**sum(b) for b in bits))


def local(order, standard):
    """Columns: new ordered pair states, expressed in the standard basis."""
    labels = list(standard)
    r = eye(2)
    for i, x in enumerate(order):
        k = labels.index(x)
        while k > i:
            labels[k-1], labels[k] = labels[k], labels[k-1]
            r = r*swaps[k-1]
            k -= 1
    return r


def adjacent(t):
    p = list(V)
    p[t], p[t+1] = p[t+1], p[t]
    blocks = [local([p[j] for j in nbr(i)], nbr(p[i])) for i in V]
    m = kron(*blocks)
    # Swap the destination node axes; minus for the reversed half-spin edge.
    return -m.extract([bits.index(tuple(b[j] for j in p)) for b in bits], range(32))


def paper_orders():
    # Eq. (11) in arXiv:2302.00072: bulk faces in slots J5,...,J10
    rows = [(1,2,3,4,5,6),(7,8,1,9,2,3),(10,4,7,5,8,1),
            (6,9,10,2,4,7),(3,5,6,8,9,10)]
    # Eqs. (22)-(23): triples on nodes adjacent to external legs J1,...,J4;
    # the external intertwiner couples (J1,J2) and (J3,J4).
    triples = [(0,1,2),(0,3,4),(1,3,5),(2,4,5)]
    return [[next(j for j in V if i != j and set(r)&set(rows[j]) == {r[k] for k in ks})
             for ks in triples] for i,r in enumerate(rows)]


def main():
    H = Matrix.hstack(*Matrix.vstack(*(adjacent(i)-eye(32) for i in range(4))).nullspace())
    assert H.cols == 2
    H = D*H  # orthonormal archived coordinates
    P = H*(H.T*H).inv()*H.T
    orders = paper_orders()
    assert orders == [[(i+k)%5 for k in (1,2,3,4)] for i in V]
    C = D*kron(*(local(order,nbr(i)) for i,order in enumerate(orders)))*D.inv()
    probe = C[:,[0,31]].T
    G = s.simplify(probe*P*probe.T)
    canonical = P.extract([0,31],[0,31])
    assert canonical == diag(s.Rational(13,80),0) and G.det() != 0
    print('canonical Gram:',canonical,'paper Gram:',G,'det:',G.det())
    # Unique symmetric patterns taking paper-channel values (1,0) and (0,1).
    shapes = s.simplify(P*probe.T*G.inv())
    assert probe*shapes == eye(2) and shapes*probe*P == P
    print('patterns (rows in canonical binary order):',shapes)
    def array(m):
        return np.array(m,dtype=float)
    P,probe,shapes = map(array,(P,probe,shapes))
    for L in (8,12):
        data = json.loads((Path(__file__).parent/'results'/f'assembled-k3-dl{L}.json').read_text())
        c = np.array(data['coarse'][0]['entries'])
        def ratio(x):
            a,b = probe@x
            return b/a
        for row in data['results']:
            shells = sorted(row['spin_shell_contributions'],key=lambda x:x['max_two_spin'])
            for k,w in zip(shells,np.cumsum([x['entries'] for x in shells],axis=0)):
                # For a general vector, fitting the two raw readings also picks up non-invariant parts.
                assert np.linalg.norm(shapes@(probe@(P@w))-P@w) < 1e-13*np.linalg.norm(w)
                print(L,k['max_two_spin']/2,row['ordering'],'ratios coarse/fine',ratio(c),ratio(w),
                      'ratio change (%), full/projected',100*(ratio(w)/ratio(c)-1),
                      100*(ratio(P@w)/ratio(P@c)-1))
if __name__ == '__main__':
    main()
