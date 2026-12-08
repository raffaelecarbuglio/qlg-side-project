"""Small exact-enumeration calibration using the cyclic routing in the published Julia code."""
from functools import lru_cache
from itertools import product
from math import prod, sqrt
from sympy import S
from sympy.physics.wigner import wigner_6j
import numpy as np
import opt_einsum as oe
from qlg.spins import vertex_ranges, intertwiner_range

BULK = [(1,2,3,4,5,6),(7,8,1,9,2,3),(10,4,7,5,8,1),
        (6,9,10,2,4,7),(3,5,6,8,9,10)]


@lru_cache(None)
def six(*js):
    return float(wigner_6j(*(j*S.Half for j in js)))


def phase(x):
    assert x % 2 == 0
    return (-1)**(x//2)


def cyclic_control(backend, L):
    vertex = lru_cache(None)(lambda js: backend.vertex(js,L))
    total, valid = np.zeros(2), 0
    for j in product(range(2), repeat=10):
        labels=[(1,)*4+tuple(j[x-1] for x in row) for row in BULK]
        ranges=[vertex_ranges(js) for js in labels]
        if not all(all(rr) for rr in ranges):
            continue
        valid += 1
        args=[]
        for t,(js,rr) in enumerate(zip(labels,ranges)):
            x,y,z=js[6],js[8],js[9]
            right=intertwiner_range(x,y,z,1)
            assert right == ranges[t-1][1]
            rec=np.array([[six(1,x,i,y,z,k)*sqrt((i+1)*(k+1))*phase(1+x+z-y)
                           for i in rr[4]] for k in right])
            a=np.tensordot(rec,vertex(js),axes=1)
            a*=np.array([phase(1+z+i) for i in rr[3]])[None,:,None,None,None]
            args.extend((a,[(t-1)%5,5+(t+3)%5,5+t,t,10]))
        total+=(-1)**sum(j)*prod(1+x for x in j)*oe.contract(*args,[10],optimize='greedy')
    assert valid == 16
    return total
