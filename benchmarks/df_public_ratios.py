"""Reanalyse paired cumulative five-cell trials; pass the upstream checkout root."""
import argparse
from pathlib import Path
import numpy as np


def read(root,L):
    p=root/'data/vertex_renormalization/jb_0.5/monte_carlo/Nmc_100000/EPRL/immirzi_0.1'/f'Dl_{L}/weight_1.0'
    a=np.stack([[np.loadtxt(p/f'ib_{i}/ampls_cutoff_10_trial_{t}.csv',
                            delimiter=',',skiprows=1,usecols=0) for i in (0,1)] for t in range(1,21)])
    assert a.shape==(20,2,21) and np.all(a[:,:,0]==0) and np.isfinite(a).all()
    return a[:,:,1:]


def ratios(a):
    def ratio(m): return m[...,1,:]/m[...,0,:]
    return ratio(a.mean(0)),ratio((a.sum(0)-a)/(len(a)-1))


def se(jack):
    return np.sqrt(len(jack)-1)*np.std(jack,axis=0)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('author_checkout',type=Path)
    p=parser.parse_args().author_checkout
    for L in (0,8,9,10):
        a=read(p,L); R,J=ratios(a)
        for k,r,e in zip(np.arange(1,21)/2,R,se(J)):
            print(f'L={L} K={k:g} R={r:.8f} se={e:.8f}')
        print('K 3->10: relative change (%) and paired SE',
              100*(R[-1]/R[5]-1),100*se(J[:,-1]/J[:,5]))
        print('K=0.5 calibration: channels, SE',a[:,:,0].mean(0),
              a[:,:,0].std(axis=0,ddof=1)/np.sqrt(len(a)))
