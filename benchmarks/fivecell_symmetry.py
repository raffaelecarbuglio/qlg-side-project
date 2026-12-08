"""Finite permutation audit in the archived sorted-face, normalized 4jm basis."""
from itertools import permutations, combinations, product
from functools import reduce
from pathlib import Path
import json
import numpy as np
from sympy import S
from sympy.physics.wigner import wigner_3j

D = Path(__file__).parent / "results"
T = list(combinations(range(5), 4))
I = np.eye(32)
norm = np.linalg.norm


def basis():
    B = np.zeros((2, 2, 2, 2, 2))
    h = S.Half
    for i in (0, 1):
        for bits in product(range(2), repeat=4):
            a,b,c,d = [n-h for n in bits]
            m = a+b
            if m+c+d == 0:
                B[(i,)+bits] = ((-1)**(i+m) * (2*i+1)**h *
                    wigner_3j(h,h,i,a,b,-m) * wigner_3j(i,h,h,m,c,d))
    return B


def action(p, B):
    def mapped(face):
        return tuple(sorted(p[x] for x in face))
    dest, blocks = [], []
    for t in T:
        dest.append(T.index(mapped(t)))
        faces = [mapped(f) for f in combinations(t, 3)]
        axes = [faces.index(f)+1 for f in sorted(faces)]
        blocks.append(B.reshape(2,16) @ B.transpose(0,*axes).reshape(2,16).T)
    # Reversing a directed half-spin edge changes its epsilon by -1.
    parity = (-1)**sum(a>b for a,b in combinations(dest,2))
    mat = reduce(np.kron, blocks).reshape((2,)*10)
    mat = mat.transpose(*np.argsort(dest),5,6,7,8,9).reshape(32,32)
    return parity, parity*mat


def main():
    B = basis()
    group = {p:action(p,B) for p in permutations(range(5))}
    for p,(_,g) in group.items():
        for q in ((1,0,2,3,4),(1,2,3,4,0)):
            assert np.allclose(g @ group[q][1], group[tuple(p[k] for k in q)][1], atol=2e-14)
    even = sum(g for sign,g in group.values() if sign==1)/60
    sym = sum(g for _,g in group.values())/120
    alt = even-sym
    for P in (sym,alt,even):
        assert np.allclose(P.T,P) and np.allclose(P@P,P)
    assert [round(np.trace(P)) for P in (sym,alt,even)] == [2,2,4]
    # Choose the orientation of the symmetric plane reproducibly from basis
    # entries 00000 and 00101 (zero-based C-order entries 0 and 5).
    u0 = sym[:,0] / norm(sym[:,0])
    v0 = sym[:,5] - u0*(u0@sym[:,5])
    v0 /= norm(v0)
    def angle(x, c):
        a,b = u0@c, v0@c
        X,Y = u0@x, v0@x
        return np.degrees(np.arctan2(a*Y-b*X, a*X+b*Y))
    print("ranks: S5 invariant, sign, A5 invariant:",*[round(np.trace(P)) for P in (sym,alt,even)])
    print("L K order | relative residual % | residual squared-norm fractions %: invariant, sign, rest | A5-projected residual % | S5 signed angles cumulative and shell (deg)")
    for l in (8,12):
        data=json.loads((D/f"assembled-k3-dl{l}.json").read_text())
        assert data["status"]=="completed" and data["boundary_tetrahedra"]==list(map(list,T))
        c=np.array(data["coarse"][0]["entries"])
        ref = json.loads((D/"assembled-k3-dl12.json").read_text())["coarse"][0]["entries"]
        # Freeze the probe using only the L=12 coarse vector; no five-cell fit.
        psi = (u0@ref)*v0 - (v0@ref)*u0
        psi /= norm(psi)
        print("frozen probe: coarse response / norm (%)", l, 100*(psi@c)/norm(c))
        for row in data["bf_checks"]:
            w=np.array(row["entries"])
            assert norm(w-sym@w)/norm(w) < 1e-12
            print("BF outside S5 invariant / norm", norm(w-sym@w)/norm(w))
        for row in data["results"]:
            shells=sorted(row["spin_shell_contributions"],key=lambda s:s["max_two_spin"])
            for k,w in enumerate(np.cumsum([s["entries"] for s in shells],axis=0),1):
                r=w-c*(c@w/(c@c))
                u,v=even@c,even@w
                print(l,k/2,row["ordering"], *[f"{a:.7g}" for a in
                    [100*norm(r)/norm(w), *[100*(norm(P@r)/norm(r))**2 for P in (sym,alt,I-even)],
                     100*norm(v-u*(u@v/(u@u)))/norm(v), angle(w,c),
                     angle(np.array(shells[k-1]["entries"]),c)]])
            print("frozen probe: signed fine responses / norm (%)", l,row["ordering"],
                  [float(100*(psi@x)/norm(x)) for x in np.cumsum([s["entries"] for s in shells],axis=0)])
            print("coarse, fine at K=1.5: outside A5 (%)",*[100*norm(x-even@x)/norm(x) for x in (c,w)])
if __name__=="__main__":
    main()
