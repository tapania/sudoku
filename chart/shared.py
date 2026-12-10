"""General exact-one affine branching with shared symbolic RHS across children."""
from chart import support_close,insert,reduce,Limit
from joint import system,affine_forms
from quadratic import bits

def children(f,g):
    # all selected choices are locally possible; parity relation is sole
    # dependence. Reuse elimination of k-1 forms with k parallel RHS bits.
    g=[j for j in g if f[j]];k=len(g);allmask=(1<<k)-1;p={}
    for i,j in enumerate(g[:-1]):
        assert insert(p,f[j]>>1,(1<<i)^((f[j]&1)*allmask))[0]
    lin=[];const=[]
    for a in f:
        x=a>>1;y=(a&1)*allmask
        for h in sorted(p,reverse=True):
            if x>>h&1:v,c=p[h];x^=v;y^=c
        lin.append(x<<1);const.append(y)
    for j in range(k):yield [a|(b>>j&1) for a,b in zip(lin,const)]

def solve(b,rows,K=2,wcap=2,nodecap=100000):
    _,gs,_=system(b,rows,False);af=affine_forms(len(rows),gs,[(i,) for i in range(len(rows))]);info={'nodes':0,'linear':0,'groups':0,'pairs':0}
    if af is None:return 0,[],info
    def visit(f,cap,want):
        info['nodes']+=1
        if info['nodes']>nodecap:raise Limit(info)
        f,r,d=support_close(f,gs);info['linear']+=r
        if f is None:return 0,[]
        g=max(([i for i in g if f[i]] for g in gs),key=len,default=[])
        if len(g)<=2:
            live=0
            for a in f:live|=a&~1
            free=list(bits(live));c=1<<len(free);c=c if cap is None else min(c,cap)
            w=[1|sum(1<<j for k,j in enumerate(free) if x>>k&1) for x in range(min(c,want))]
            return c,[tuple(i for i,a in enumerate(f) if (a&x).bit_count()%2) for x in w]
        if len(g)==3:
            from affine_solver import restrict
            branches=(restrict(f,(f[g[0]],)),restrict(f,(f[g[0]]^1,f[g[1]])));info['pairs']+=1
        else:branches=children(f,g);info['groups']+=1
        total=0;ws=[]
        for ff in branches:
            if ff is None:continue
            c,w=visit(ff,None if cap is None else cap-total,max(0,want-len(ws)));total+=c;ws.extend(w)
            if cap is not None and total>=cap:break
        return total,ws
    c,w=visit(af[0],K,wcap);return c,w,info
