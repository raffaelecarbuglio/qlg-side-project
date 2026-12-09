"""One local second 1->5 move; all spins in twice-spin units internally."""
import argparse, json, time, math, tempfile, hashlib
from functools import lru_cache
from itertools import combinations as C
from pathlib import Path
import numpy as np
import opt_einsum as oe
from benchmarks.check_fivecell import canonical_vertex
from benchmarks.fivecell_checks import epsilon_walks, matrix_phase
from benchmarks.fivecell_homogeneous import D,kron,local,nbr,paper_orders
from benchmarks.matched_boundary import strand_signs
from benchmarks.refinement import BasisMaps, complex_layout
from qlg.backend import NativeBackend,digest

ROOT=tuple(range(5))
def children(parent,z):
    return [(z,)+tuple(parent[(i+j)%5] for j in (1,2,3,4)) for i in range(5)]

def graph(cells):
    g=complex_layout(sorted(set.union(*(set(c) for c in cells))),cells)
    for n in g['nodes']:
        for k in ('tetrahedra','faces'):
            n[k]=tuple(tuple(sorted(s)) for s in n[k])
    return g

class Star:
    def __init__(self,parent,z,k):
        parent=sorted(parent)
        es=list(C(parent,2))
        self.legs=[tuple(sorted((*e,z))) for e in es]
        self.faces=list(C(parent,3))
        self.x=np.indices((k+1,)*10,dtype=np.int8).reshape(10,-1)
        self.masks=[]
        for tri in self.faces:
            a=self.x[[es.index(e) for e in C(tri,2)]]
            sm=a.sum(0);mx=a.max(0)
            self.masks.append([((sm+b)%2==0)&(2*np.maximum(mx,b)<=sm+b) for b in range(k+1)])
    def rows(self,context):
        valid=np.logical_and.reduce([m[b] for m,b in zip(self.masks,context)])
        for row in self.x[:,valid].T:
            yield dict(zip(self.legs,map(int,row)))

@lru_cache(None)
def path(shapes,inputs,outputs):
    ids={t:i for i,t in enumerate(sorted(set(sum(inputs,()))))}
    eq=','.join(''.join(oe.get_symbol(ids[t]) for t in n) for n in inputs)+'->'+''.join(oe.get_symbol(ids[t]) for t in outputs)
    return oe.contract_expression(eq,*shapes,optimize='greedy')

def glue(arrays,inputs,outputs):
    return path(tuple(a.shape for a in arrays),tuple(inputs),tuple(outputs))(*arrays)

def pref(spins,signs,weighted):
    return (-1)**sum(signs[f]*j for f,j in spins.items())*math.prod(spins[f]+1 for f in weighted)

class Raw(dict):
    def __init__(self,b,L):
        super().__init__();self.b=b;self.L=L;self.sec=0.
    def __missing__(self,key):
        t=time.monotonic();self[key]=self.b.vertex(key,self.L);self.sec+=time.monotonic()-t
        return self[key]

def run(b,k,L,raw,check,child=0,checkpoint=None):
    tic=time.monotonic();pre=(len(raw),raw.sec)
    outer=children(ROOT[::-1],5)
    outer=outer[child:]+outer[:child]; target=outer[0]
    inner=children(target,6)
    one,five,nine=[graph(c) for c in ([ROOT],outer,inner+outer[1:])]
    boundary=one['boundary_tetrahedra']
    assert boundary==five['boundary_tetrahedra']==nine['boundary_tetrahedra']
    exterior={f:1 for t in boundary for f in C(t,3)}
    star,patch=Star(ROOT,5,k),Star(target,6,k)
    maps=BasisMaps(b);cache={}
    def A(n,s):return canonical_vertex(maps,n,s,raw,cache)
    def inputs(ns):return tuple(n['tetrahedra'] for n in ns)
    n1=one['nodes'][0]; ns=five['nodes']; n9=nine['nodes']; inp=inputs(ns); inp9=inputs(n9)
    w1=glue([A(n1,exterior)],inputs([n1]),boundary)*pref(exterior,strand_signs(one),())
    w5=np.zeros((2,)*5,dtype=np.longdouble); w9=w5.copy();wd=w5.copy()
    sg5,sg9=strand_signs(five),strand_signs(nine)
    if check: walks=epsilon_walks(nine)
    blocks={};ntotal=0; nsingle=0; actual_inner=0;times=[]
    for row in star.rows((1,)*10):
        s=exterior|row
        arr=[A(n,s) for n in ns]
        w5+=pref(s,sg5,row)*glue(arr,inp,boundary)
        context=tuple(s[f] for f in patch.faces)
        if context not in blocks:
            started=time.monotonic();nnew=len(raw);native=raw.sec
            saved=(checkpoint/(''.join(map(str,context))+'.npz')) if checkpoint else None
            if saved is not None and saved.exists():
                with np.load(saved,allow_pickle=False) as data:
                    accum=data['block'];n=int(data['n'])
                    assert accum.shape==arr[0].shape and n>0 and np.isfinite(accum).all()
                reused=True
            else:
                accum=np.zeros_like(arr[0],dtype=np.longdouble);n=0
                for r in patch.rows(context):
                    ss=s|r
                    accum+=pref(r,sg9,r)*glue([A(v,ss) for v in n9[:5]],inp9[:5],inp[0])
                    n+=1
                accum=np.asarray(accum,float);reused=False
                assert n>0 and np.isfinite(accum).all()
                if saved is not None:
                    with tempfile.NamedTemporaryFile(dir=checkpoint,delete=False) as tmp:
                        np.savez(tmp,block=accum,n=n)
                    Path(tmp.name).replace(saved)
            blocks[context]=(accum,n);actual_inner+=n
            times.append(dict(context=context,assignments=n,new_vertices=len(raw)-nnew,native_s=raw.sec-native,seconds=time.monotonic()-started,reused=reused))
            if k==3 and (len(blocks)%16==0 or len(blocks) in (1,367)):
                print(f'{len(blocks)}/367 blocks, {actual_inner} inner terms, {len(raw)} vertices, {time.monotonic()-tic:.1f} s',flush=True)
        block,n=blocks[context];ntotal+=n;nsingle+=1
        w9+=pref(s,sg9,row)*glue([block,*arr[1:]],inp,boundary)
        if check:
            for r in patch.rows(context):
                ss=s|r
                phase=matrix_phase(walks,ss)
                wd+=phase*math.prod(ss[f]+1 for f in nine['face_indices'])*glue([A(v,ss) for v in n9],inp9,boundary)
    assert (nsingle,len(blocks),actual_inner,ntotal)=={1:(16,8,128,256),2:(721,81,43591,391217),3:(7919,367,2567296,56738207)}[k]
    err=float(np.max(abs(w9-wd))/np.max(abs(w9))) if check else None
    if check: assert err<1e-10,err
    Q=np.array((D*kron(*(local(order,nbr(i)) for i,order in enumerate(paper_orders())))*D.inv())[:,[0,31]].T,float)
    levels={}
    for name,w in [('one',w1),('five',w5),('nine',w9)]:
        vec=np.array(w,float).ravel()*32
        a,bb=Q@vec
        levels[name]=dict(entries=vec.tolist(),channels=[a,bb],ratio=bb/a)
    return dict(K=k/2,L=L,levels=levels,direct_max_relative_error=err,assignments=ntotal,
        outer_assignments=nsingle,contexts=len(blocks),inner_assignments_after_reuse=actual_inner,new_vertices=len(raw)-pre[0],
        native_s=raw.sec-pre[1],seconds=time.monotonic()-tic,context_timings=times)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('library',type=Path);p.add_argument('tables',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--dl',type=int,nargs='+',default=[0,1,2]);p.add_argument('--two-k',type=int,nargs='+',choices=[1,2,3],default=[1,2]);p.add_argument('--child',type=int,choices=range(5),default=0);p.add_argument('--checkpoints',type=Path,help='optional reusable directory for completed interface tensors');args=p.parse_args()
    res=dict(gamma=.1,selected_child=args.child,rho='default gamma*(j+1) build required',library_sha256=digest(args.library),runs=[])
    with tempfile.TemporaryDirectory() as work:
        for f in args.tables.iterdir():
            if f.suffix in ('.3j','.6j'):(Path(work)/f.name).symlink_to(f.resolve())
        with NativeBackend(args.library,work,.1,1,200,0) as b:
            for L in args.dl:
                raw=Raw(b,L)
                for k in args.two_k:
                    dest=None
                    if args.checkpoints is not None:
                        # Bind intermediate files to the numerical inputs and source.
                        signature=(res['library_sha256'],digest(__file__),L,k,args.child,
                                   [(f.name,digest(f)) for f in sorted(args.tables.iterdir()) if f.suffix in ('.3j','.6j')])
                        dest=args.checkpoints/hashlib.sha256(json.dumps(signature).encode()).hexdigest()
                        dest.mkdir(parents=True,exist_ok=True)
                    rec=run(b,k,L,raw,k==1,args.child,dest);res['runs'].append(rec)
                    args.output.write_text(json.dumps(res,indent=2)+'\n')
                    print(L,k,[a['ratio'] for a in rec['levels'].values()],rec['seconds'],flush=True)
if __name__=='__main__':main()
