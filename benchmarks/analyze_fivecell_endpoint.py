"""Reproduce the finite-cutoff comparisons using only Python's standard library."""
import json
from math import dist, fsum, hypot, isfinite
from pathlib import Path

DATA = Path(__file__).parent / "results"
ORDERS = ("ascending", "descending")


def read(name):
    report = json.loads((DATA / name).read_text())
    assert report["status"] == "completed"
    return report


def relmax(a, b):
    return max(abs(x-y) for x, y in zip(a, b)) / max(map(abs, a+b))


def unit(v):
    n = hypot(*v)
    return [x/n for x in v]


def fit(coarse, fine):
    # Orthogonal projection onto the line through the one-cell vector.
    z = fsum(x*y for x, y in zip(coarse, fine)) / fsum(x*x for x in coarse)
    residual = [y-z*x for x, y in zip(coarse, fine)]
    return z, hypot(*residual)/hypot(*fine)


def main():
    old = {8: read("2026-10-19-fivecell.json"),
           12: read("2026-11-08-fivecell-k1-l12-levante.json")}
    runs = {l: read(f"assembled-k3-dl{l}.json") for l in (8, 12)}
    for key in ("source", "source_files_sha256", "backend_source_revision",
                "rho_convention", "measure", "normalization", "accuracy", "gamma",
                "boundary_j", "boundary_tetrahedra", "internal_faces"):
        assert runs[8][key] == runs[12][key], key
    v = {}
    print("L K order Z residual(%) norm(W5) archived-K1-relative-max-error")
    for l, report in runs.items():
        coarse, = report["coarse"]
        c = coarse["entries"]
        assert coarse["dl"] == l and len(c) == 32
        assert sorted(r["ordering"] for r in report["results"]) == list(ORDERS)
        for row in report["results"]:
            o = row["ordering"]
            assert (row["dl"], row["two_k"], row["spin_assignments"]) == (l, 3, 7919)
            shells = sorted(row["spin_shell_contributions"], key=lambda s:s["max_two_spin"])
            assert [s["max_two_spin"] for s in shells] == [1, 2, 3]
            assert all(len(s["entries"]) == 32 and all(map(isfinite,s["entries"])) for s in shells)
            for k in (1, 2, 3):
                w = [fsum(xs) for xs in zip(*(s["entries"] for s in shells[:k]))]
                if k == 3:
                    assert len(row["entries"]) == 32 and relmax(w, row["entries"]) < 1e-12
                    w = row["entries"]
                v[l,k,o] = w
                z, e = fit(c, w)
                err = ""
                if k == 2:
                    prev, = [r for r in old[l]["results"] if (r["dl"], r["two_k"], r["ordering"]) == (l,k,o)]
                    err = relmax(w, prev["entries"])
                print(l, k/2, o, f"{z:.8e} {100*e:.6f} {hypot(*w):.8e}", err)
    for k in (1, 2, 3):
        for o in ORDERS:
            a,b = v[8,k,o],v[12,k,o]
            print("L 8->12", k/2, o, "raw max change %, unit-direction distance %",
                  100*relmax(a,b), 100*dist(unit(a),unit(b)))
        for l in runs:
            a,b = [v[l,k,o] for o in ORDERS]
            print("frame diff", l,k/2, "raw max %, unit-direction distance %",100*relmax(a,b),100*dist(unit(a),unit(b)))
    for l in runs:
        for o in ORDERS:
            for k in (1,2):
                a,b = v[l,k,o], v[l,k+1,o]
                print("K step", l,o,k/2,(k+1)/2,"norm ratio, unit-direction distance %",
                      hypot(*b)/hypot(*a),100*dist(unit(a),unit(b)))


if __name__ == "__main__":
    main()
