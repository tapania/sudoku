import itertools as it,time
ALL=(1<<81)-1
T=[sum(1<<(9*r+c) for r,c in enumerate(p)) for p in it.permutations(range(9)) if all(len({p[r]//3 for r in range(b,b+3)})==3 for b in (0,3,6))]
PUZZLES='''85...24..72......9..4.........1.7..23.5...9...4...........8..7..17..........36.4.
..53.....8......2..7..1.5..4....53...1..7...6..32...8..6.5....9..4....3......97..
12..4......5.69.1...9...5.........7.7...52.9..3......2.9.6...5.4..9..8.1..3...9.4
...57..3.1......2.7...234......8...4..7..4...49....6.5.42...3.....7..9....18.....
7..1523........92....3.....1....47.8.......6............9...5.6.4.9.7...8....6.1.
1....7.9..3..2...8..96..5....53..9...1..8...26....4...3......1..4......7..7...3..
1...34.8....8..5....4.6..21.18......3..1.2..6......81.52..7.9....6..9....9.64...2
...92......68.3...19..7...623..4.1....1...7....8.3..297...8..91...5.72......64...
.6.5.4.3.1...9...8.........9...5...6.4.6.2.7.7...4...5.........4...8...1.5.2.3.4.
7.....4...2..7..8...3..8.799..5..3...6..2..9...1.97..6...3..9...3..4..6...9..1.35
....7..2.8.......6.1.2.5...9.54....8.........3....85.1...3.2.8.4.......9.7..6....
100007090030020008009600500005300900010080002600004000300000010040000007007000300
800000000003600000070090200050007000000045700000100030001000068008500010090000400'''.splitlines()
def bits(x):
 while x:
  b=x&-x;yield b.bit_length()-1;x^=b
def union(xs):
 r=0
 for x in xs:r|=x
 return r
def init(p):
 assert len(p)==81 and all(c in '0123456789.' for c in p)
 clues=[sum(1<<i for i,c in enumerate(p) if c==str(d)) for d in range(1,10)];used=sum(clues)
 return [[m for m in T if m&used==clues[d]] for d in range(9)]
def unary(ts):
 while True:
  u=list(map(union,ts));new=[]
  for i,t in enumerate(ts):
   must=ALL^union(u[:i]+u[i+1:]);new.append([x for x in t if x&must==must])
  if list(map(len,new))==list(map(len,ts)):return new
  ts=new

def gf2(ts):
 eq={};contra=False
 def insert(x,r):
  nonlocal contra
  while x:
   k=x.bit_length()-1
   if k not in eq:eq[k]=(x,r);return
   y,s=eq[k];x^=y;r^=s
  if r:contra=True
 for d,tt in enumerate(ts):
  base=tt[0];diff={}
  for t in tt[1:]:
   x=t^base
   while x:
    k=x.bit_length()-1
    if k not in diff:diff[k]=x;break
    x^=diff[k]
  for c in range(81):
   if c in diff:continue
   v=1<<c
   for k,x in sorted(diff.items()):
    if (v&x).bit_count()%2:v|=1<<k
   insert(v<<(81*d),(v&base).bit_count()%2)
 for c in range(81):insert(sum(1<<(81*d+c) for d in range(9)),1)
 forms={};req=[[] for _ in range(9)]
 for k in range(729):
  if k not in eq:forms[k]=(1<<k,0)
  else:
   x,r=eq[k];v=0
   for j in bits(x^(1<<k)):
    a,b=forms[j];v^=a;r^=b
   forms[k]=(v,r)
 for d in range(9):
  basis={}
  for c in range(81):
   v,r=forms[81*d+c];w=1<<c
   while v:
    k=v.bit_length()-1
    if k not in basis:basis[k]=(v,r,w);break
    a,b,z=basis[k];v^=a;r^=b;w^=z
   if not v:req[d].append((w,r))
 new=[[t for t in tt if all((t&w).bit_count()%2==r for w,r in req[d])] for d,tt in enumerate(ts)]
 return new,contra,len(eq)

def affine_possible(ts,others,supp,remain):
 # Necessary condition: residual occupancy belongs to the sum of affine GF(2) hulls.
 basis={};target=remain
 for k,v in zip(others,supp):
  indices=list(bits(v));base=ts[k][indices[0]];target^=base
  for z in indices[1:]:
   x=ts[k][z]^base
   while x:
    h=x.bit_length()-1
    if h not in basis:basis[h]=x;break
    x^=basis[h]
 while target:
  h=target.bit_length()-1
  if h not in basis:return False
  target^=basis[h]
 return True

def solve(p,mode,show_grid=False):
 ts=unary(init(p));initial=sum(map(len,ts));removed=0;gremoved=0;steps=0
 while True:
  N=sum(map(len,ts))
  if not all(ts):return 'UNSAT',initial,N,removed,gremoved,steps
  if N==9:
   assert union([t[0] for t in ts])==ALL
   grid=''.join(str(next(d+1 for d in range(9) if ts[d][0]>>c&1)) for c in range(81))
   assert all(c in '0.' or c==grid[i] for i,c in enumerate(p))
   houses=[[9*r+c for c in range(9)] for r in range(9)]+[[9*r+c for r in range(9)] for c in range(9)]+[[9*r+c for r in range(a,a+3) for c in range(b,b+3)] for a in range(0,9,3) for b in range(0,9,3)]
   assert all({grid[i] for i in h}==set('123456789') for h in houses)
   if show_grid: print(grid)
   return 'SOLVED',initial,N,removed,gremoved,steps
  if mode=='unary':return 'STALL',initial,N,removed,gremoved,steps
  if mode=='gf2':
   new,contra,_=gf2(ts)
   if contra:return 'UNSAT',initial,N,removed,gremoved,steps
   gremoved+=N-sum(map(len,new));new=unary(new)
  else:
   u=list(map(union,ts));R={}
   for i in range(9):
    for j in range(9):
     if i==j:continue
     must=ALL^union(u[k] for k in range(9) if k not in (i,j))
     R[i,j]=[sum(1<<b for b,y in enumerate(ts[j]) if not x&y and (x|y)&must==must) for x in ts[i]]
   if mode in ('path','cover','hybrid','affine'):
    cm=[[sum(1<<a for a,t in enumerate(tt) if t>>c&1) for c in range(81)] for tt in ts]
    while True:
     delta=0
     for i in range(9):
      for j in range(i+1,9):
       rij=R[i,j];rji=R[j,i];others=[k for k in range(9) if k not in (i,j)]
       for a,row in enumerate(rij):
        for b in bits(row):
         supp=[R[i,k][a]&R[j,k][b] for k in others];ok=all(supp)
         if ok and mode in ('cover','hybrid','affine'):
          remain=ALL^(ts[i][a]|ts[j][b])
          for c in bits(remain):
           if not any(s&cm[k][c] for k,s in zip(others,supp)):ok=False;break
         if ok and mode=='affine':ok=affine_possible(ts,others,supp,remain)
         if not ok:rij[a]^=1<<b;rji[b]^=1<<a;delta+=1
     removed+=delta;steps+=1
     if not delta:break
   new=[[t for a,t in enumerate(tt) if all(R[i,j][a] for j in range(9) if i!=j)] for i,tt in enumerate(ts)]
   if mode=='hybrid' and all(new):
    new2,contra,_=gf2(new)
    if contra:return 'UNSAT',initial,N,removed,gremoved,steps
    gremoved+=sum(map(len,new))-sum(map(len,new2));new=new2
   new=unary(new)
  if sum(map(len,new))==N:return 'STALL',initial,N,removed,gremoved,steps
  ts=new;steps+=1
if __name__=='__main__':
 import sys
 print('templates',len(T),flush=True)
 if len(sys.argv)>2 and sys.argv[2]=='--puzzle':
  print(solve(sys.argv[3],sys.argv[1],True));sys.exit()
 for idx,p in enumerate(PUZZLES):
  if len(sys.argv)>2 and idx not in list(map(int,sys.argv[2:])):continue
  for m in sys.argv[1].split(','):
   start=time.perf_counter();z=solve(p,m);print(idx+1,m,z,'sec',round(time.perf_counter()-start,3),flush=True)
