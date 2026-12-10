"""Exact affine quotient for multi-choice XOR. No recursive guesses.
Returns STALL if the nonlinear quotient cannot be reduced further.
"""
from functools import reduce
from operator import xor
import csv,sys,random

def xs(xs): return reduce(xor,xs,0)
def add(B,x,tag=0):
    for k in sorted(B,reverse=True):
        if x>>k&1: v,w=B[k];x^=v;tag^=w
    if x:B[x.bit_length()-1]=(x,tag);return True
    return False

def red(B,x):
    tag=0
    for k in sorted(B,reverse=True):
        if x>>k&1:v,w=B[k];x^=v;tag^=w
    return x,tag

def stabilizer(D):
    if len(D)%2:return []
    base=min(D);B={};out=[]
    for x in sorted(D):
        h=x^base
        if h and red(B,h)[0] and all(t^h in D for t in D):
            add(B,h);out.append(h)
            if 1<<len(out)==len(D):break
    return out

def solve(dom,target):
    dom=list(map(set,dom));stages=[]
    while True:
        if not all(dom):return 'UNSAT',None,stages
        # All singleton domains: exact directly.
        if all(len(d)==1 for d in dom):
            sol=[next(iter(d)) for d in dom]
            if xs(sol)!=target:return 'UNSAT',None,stages
            break
        B={};moves=[]
        for i,D in enumerate(dom):
            for h in stabilizer(D):
                add(B,h,1<<len(moves));moves.append((i,h))
        if not B:
            # Even without translations, a global affine contradiction is sound.
            A={};r=target
            for D in dom:
                base=min(D);r^=base
                for d in D:add(A,d^base)
            return ('UNSAT' if red(A,r)[0] else 'STALL'),None,stages
        reps=[];new=[]
        for D in dom:
            rep={}
            for d in sorted(D):rep.setdefault(red(B,d)[0],d)
            reps.append(rep);new.append(set(rep))
        stages.append((B,moves,reps,target,tuple(map(len,dom)),tuple(map(len,new))))
        target=red(B,target)[0];dom=new
    for B,moves,reps,target,_,_ in reversed(stages):
        sol=[r[x] for r,x in zip(reps,sol)]
        rem,tag=red(B,target^xs(sol));assert rem==0
        for j,(i,h) in enumerate(moves):
            if tag>>j&1:sol[i]^=h
    return 'SOLVED',sol,stages

def exact(D,r):
    import itertools
    return [t for t in itertools.product(*D) if xs(t)==r]

def selftest():
    rng=random.Random(71321);n=10000;solved=unsat=stall=0
    for _ in range(n):
        D=[set(rng.sample(range(16),rng.randrange(1,9))) for _ in range(rng.randrange(1,5))];r=rng.randrange(16)
        status,x,_=solve(D,r);e=exact(D,r)
        if status=='SOLVED':assert tuple(x) in e;solved+=1
        elif status=='UNSAT':assert not e;unsat+=1
        else:stall+=1
    print('random exact crosscheck',n,solved,unsat,stall)
    # Non-affine six-element set projects to two points after factoring a partner's direction.
    D=[{0,1},{0,1,2,3,4,6}];status,x,s=solve(D,5);assert status=='SOLVED' and len(s)>=2
    print('cascade example',D,x,[(a,b,len(B)) for B,_,_,_,a,b in s])

def sudoku():
    sys.path.insert(0,'../legacy');from shtuka_sudoku import unary,init,ALL
    for line in open('../puzzles.tsv'):
        name,p=line.strip().split('\t');D=unary(init(p));status,x,st=solve(D,ALL)
        if x:assert all(t in d for t,d in zip(x,D)) and xs(x)==ALL and sum(t.bit_count() for t in x)==81
        print(name,status,sum(map(len,D)),len(st),sum(len(B) for B,*_ in st),sum(st[-1][-1]) if st else sum(map(len,D)),sep=',')
if __name__=='__main__':selftest();sudoku()
