"""Cluster affine-hull descent and exact tree-support reduction."""
from cycle import insert,reduce,xor,sig,setup,count,hull,basis
from fusion import fusion

def nullspace(rows,n):
    p={}
    for r in rows:insert(p,r)
    for i in range(n):
        if i in p:continue
        x=1<<i
        for h,(v,t) in sorted(p.items()):x|=((x&v).bit_count()&1)<<h
        yield x

def tree_support(fs,d):
    s=setup(fs,d);q=s['q']
    if not q:return fs,0
    ws=s['ws'];keys=s['keys'];valid=[None]*q;bottom=[None]*q
    for i in reversed(s['order']):
        a=[j for j in range(len(ws[i])) if all(keys[c][0][j] in bottom[c] for c in s['children'][i])]
        valid[i]=a;bottom[i]={keys[i][1][j] for j in a} if i else ({0} if a else set())
    if not valid[0]:return None,0
    for i in s['order'][1:]:
        allowed={keys[i][0][j] for j in valid[s['par'][i]]};valid[i]=[j for j in valid[i] if keys[i][1][j] in allowed]
    out=[(b,[ws[i][j] for j in valid[i]]) for i,(b,w) in enumerate(fs)]
    return out,sum(len(w) for b,w in fs)-sum(len(w) for b,w in out)

def tree_equations(fs,d):
    s=setup(fs,d)
    if not s['q']:return {}
    at=0;ss=dict(s);local=[];forms=[]
    for b,w in zip(s['bs'],s['ws']):
        local.append([v<<at for v in w]);forms.extend(b);at+=len(b)
    ss['local']=local;a=hull(ss)
    if a is None:return None
    x,span=a;p={}
    for z in nullspace([v for v,t in span.values()],at):
        v=xor(forms[j] for j in range(at) if z>>j&1);t=(x&z).bit_count()&1
        ok,r=insert(p,v,t)
        if not ok and r:return None
    return p

def affine_step(fs,d,global_tree=False):
    p=tree_equations(fs,d) if global_tree else {}
    if p is None:return None,0,None
    for b,w in fs:
        if not w:return None,0,None
        a=w[0]
        for z in nullspace([v^a for v in w],len(b)):
            v=xor(b[j] for j in range(len(b)) if z>>j&1);t=(a&z).bit_count()&1
            ok,r=insert(p,v,t)
            if not ok and r:return None,0,None
    if not p:return fs,d,None
    # express each old ambient variable in new free coordinates + constant
    chart=[];free=0
    for i in range(d):
        if i not in p:chart.append(2<<free);free+=1
        else:
            v,t=p[i];v^=1<<i;f=t
            while v:
                h=v.bit_length()-1;f^=chart[h];v^=1<<h
            chart.append(f)
    out=[]
    for b,w in fs:
        a=[xor(chart[j] for j in range(d) if v>>j&1) for v in b]
        P={};bs=[];ids=[]
        for j,v in enumerate(a):
            if insert(P,v>>1,1<<len(bs))[0]:bs.append(v>>1);ids.append(j)
        ms=[reduce(P,v>>1) for v in a];const=sum((v&1)<<j for j,v in enumerate(a));nw=[]
        for x in w:
            y=x^const;z=sum(((y>>j)&1)<<i for i,j in enumerate(ids))
            if sig(ms,z)==y:nw.append(z)
        if not nw:return None,0,None
        if len(nw)==1<<len(bs):continue # all assignments on new factor span allowed
        out.append((bs,sorted(set(nw))))
    return out,free,chart

def descend(fs,d,cap=64,rounds=4,global_tree=False):
    info={'d0':d,'k0':setup(fs,d)['kappa'],'merges':0,'labels_pruned':0,'rounds':0,'gain':0,'charts':[]}
    for _ in range(rounds):
        old=(len(fs),d,sum(len(w) for b,w in fs));info['rounds']+=1
        fs,st=fusion(fs,d,cap);info['merges']+=st['merges']
        fs,n=tree_support(fs,d);info['labels_pruned']+=n
        if fs is None:return None,0,info
        fs,d2,chart=affine_step(fs,d,global_tree=global_tree);info['gain']+=d-d2;d=d2
        if chart is not None:info['charts'].append(chart)
        if fs is None:return None,0,info
        if old==(len(fs),d,sum(len(w) for b,w in fs)):break
    info.update(d=d,kappa=setup(fs,d)['kappa'],factors=len(fs),labels=sum(len(w) for b,w in fs))
    return fs,d,info

def restore(word,info):
    for chart in reversed(info['charts']):
        word=sum(((f&((word<<1)|1)).bit_count()&1)<<j for j,f in enumerate(chart))
    return word

def test():
    from random import Random
    R=Random(519235);gains=0;bad=0
    for k in range(600):
        d=R.randrange(1,9);fs=[]
        for _ in range(R.randrange(0,8)):
            b=basis(R.randrange(1<<d) for _ in range(R.randrange(1,5)))
            w=[i for i in range(1<<len(b)) if R.randrange(3)]
            fs.append((b,w))
        expect=count(setup(fs,d),cap=None)[0]
        for mode in (False,True):
            out,d2,info=descend(fs,d,cap=8,global_tree=mode)
            actual=0 if out is None else count(setup(out,d2),cap=None)[0]
            assert expect==actual
            if actual:
                from cycle import witness
                w=restore(witness(setup(out,d2),cap=None),info)
                assert all(sig(b,w) in ws for b,ws in fs)
            gains+=d2<d and bool(expect);bad+=out is None
    print('descent comparisons',1200,'SAT cases with dimension gain',gains,'preprocessing contradictions',bad)
if __name__=='__main__':test()
