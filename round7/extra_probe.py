from colon import *
from arithmetic import puncture_mod,quadratic_mod,exact_from_bound
from pathlib import Path
import sys,csv
root=Path(__file__).resolve().parents[1]
for p in ('round4','round5','round6'):sys.path.insert(0,str(root/p))
import cycle, generalized
from random import Random
from time import perf_counter
from collections import Counter

def boundary(n):
    d=2*n;A=[1<<(i+1)|1 for i in range(n)];B=[1<<(i+n+1)|1 for i in range(n)];C=[((a^b)&~1)|1 for a,b in zip(A,B)]
    # true predicate x=1; two product constraints imply all B=0
    p=[rectangle(A,B),rectangle(C,B)];bs=[1<<i for i in range(d)];fs=[(bs,[]),(bs,[])];t=perf_counter();count,s=count_sep(fs,d,packets=p,greedy=False,holographic=False)
    assert count==1<<n;return d,count,s,perf_counter()-t

def upper_tree(fs,d):
    s=cycle.setup(fs,d)
    if not s['q']:return 1<<d
    tab=[None]*s['q'];ws=s['ws'];keys=s['keys']
    for i in reversed(s['order']):
        D=defaultdict(int)
        for j in range(len(ws[i])):
            a=1
            for c in s['children'][i]:a*=tab[c].get(keys[c][0][j],0)
            D[keys[i][1][j] if i else 0]+=a
        tab[i]=D
    return tab[0].get(0,0)<<(d-s['rank'])

def modular_probe():
    R=Random(519268);m=32;d=94;mix=[(1<<j)|R.getrandbits(j) for j in range(d)];spec=[(0,1,2),(2,3,4),(4,5,6)]+[tuple(range(7+3*i,10+3*i)) for i in range(29)]
    fs=[];flats=[]
    for a in spec:
        b=[mix[j] for j in a];fs.append((b,list(range(7))));flats.append([(v<<1)|1 for v in b])
    c0=sum(all(not all(w>>j&1 for j in a) for a in spec[:3]) for w in range(128))*7**29
    s=cycle.setup(fs,d);c,r=cycle.count(s,cap=8);assert c==c0
    print('modular family d=94 m=32 exact count from prior tree',c,'kappa',s['kappa'])
    for t in (1,4,8):
        z=perf_counter();a,st=puncture_mod(flats,d,t);assert a==c%(1<<t)
        print('precision',t,'residue',a,'leaves',st['leaves'],'nodes',st['nodes'],'seconds',round(perf_counter()-z,6),'full subsets',1<<m)
    # Try a real nontrivial arithmetic contradiction: a positive upper bound
    # from tree relaxation and exact modulo count from a separate arithmetic path.
    found=0
    for it in range(200):
        d=6;fs=[];flats=[]
        for _ in range(12):
            b=R.sample([1<<j for j in range(d)],2);bad=R.randrange(4);fs.append((b,[w for w in range(4) if w!=bad]));flats.append([(v<<1)|((bad>>i)&1) for i,v in enumerate(b)])
        ref=sum(all(local_form(b,x) in w for b,w in fs) for x in range(1<<d));U=upper_tree(fs,d);assert ref<=U
        if not ref and U:
            t=U.bit_length();a,st=puncture_mod(flats,d,t);assert exact_from_bound(a,t,U)==0
            print('nontrivial arithmetic UNSAT certificate', 'seed trial',it,'upper',U,'modulus',1<<t,'residue',a,'leaves',st['leaves'],'nodes',st['nodes'],'flats',flats)
            found=1;break
    assert found

def holo_probe(mode=True):
    R=Random(519269);stats=Counter();before=after=0;peaks=[0,0];t0=perf_counter()
    for k in range(500):
        d=R.randrange(4,11);fs=[]
        for _ in range(R.randrange(3,10)):
            b=basis(R.randrange(1<<d) for j in range(R.randrange(2,5)));w=[j for j in range(1<<len(b)) if R.randrange(3)];fs.append((b,w))
        c,s=count_sep(fs,d,cap=4096,holographic=False);z,t=count_sep(fs,d,cap=4096,holographic=mode);assert c==z
        stats['applied']+=bool(t['walsh_applied']);stats['transforms']+=t['walsh_applied'];stats['trials']+=t['walsh_trials'];stats['less_work']+=t['work']<s['work'];stats['more_work']+=t['work']>s['work'];before+=s['work'];after+=t['work'];peaks[0]+=s['peak'];peaks[1]+=t['peak']
    print('holographic',mode,'500 same-tree comparisons',dict(stats),'raw products',before,after,'sum peaks',peaks,'seconds',round(perf_counter()-t0,3))

def generalized_probe():
    R=Random(519251);out=csv.writer(sys.stdout);out.writerow(['side','i','d','mode','result','exact_count','seconds','peak','boundary','work','rectangles','max_area','walsh_applied']);sys.stdout.flush()
    for n in (4,5):
        s=n*n
        for i in range(12 if n==4 else 5):
            ds=list(range(1,s+1));R.shuffle(ds);sol=[ds[(r*n+r//n+c)%s] for r in range(s) for c in range(s)];frac=(.45,.50,.55,.60)[i%4];g=[v if R.random()<frac else 0 for v in sol]
            t=perf_counter();fs,d,meta=generalized.load_general(n,g);assert fs is not None;pre=perf_counter()-t
            out.writerow([s,i,d,'preprocess','ok','',round(pre,6),'','','','','','']);sys.stdout.flush()
            t=perf_counter();st={};c=None;status='UNKNOWN'
            try:
                # Avoid quadratic planning on the largest systems. The cap
                # limits representation growth, not correctness.
                a,p,st=lift(fs);c,z=count_sep(a,d,packets=p,cap=128,workcap=50000,greedy=d<=128,holographic=True);st.update(z);status='exact';assert c>0
                if d<=20:
                    w=witness_sep(a,d,packets=p,cap=128,workcap=50000,greedy=d<=128);assert w is not None;generalized.valid_general(n,w,meta)
                    if d<=16:assert c==sum(all(local_form(b,x) in ws for b,ws in fs) for x in range(1<<d))
            except Limit as e:st.update(e.stats);status=str(e)
            out.writerow([s,i,d,'rect_holo',status,c,round(perf_counter()-t,6),st.get('peak',''),st.get('boundary',''),st.get('work',''),st.get('rectangles',''),st.get('max_area',''),st.get('walsh_applied','')]);sys.stdout.flush()

if __name__=='__main__':
    if 'generalized' in sys.argv:generalized_probe()
    else:
        for n in (32,64,128):
            d,c,s,t=boundary(n);print('wide boundary',d,'count',c,'peak',s['peak'],'boundary',s['boundary'],'products',s['work'],'seconds',round(t,6))
        modular_probe();holo_probe();holo_probe('weight')
