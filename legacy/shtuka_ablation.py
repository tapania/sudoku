"""Synchronous initial-edge ablation for Golden Nugget."""
import shtuka_sudoku as s
p='.......39.....1..5..3.5.8....8.9...6.7...2...1..4.......9.8..5..2....6..4..7.....'
ts=s.unary(s.init(p));u=list(map(s.union,ts));R={}
for i in range(9):
 for j in range(9):
  if i==j:continue
  must=s.ALL^s.union(u[k] for k in range(9) if k not in (i,j))
  R[i,j]=[sum(1<<b for b,y in enumerate(ts[j]) if not x&y and (x|y)&must==must) for x in ts[i]]
cm=[[sum(1<<a for a,t in enumerate(tt) if t>>c&1) for c in range(81)] for tt in ts]
edge=path=cover=affine=0
for i in range(9):
 for j in range(i+1,9):
  others=[k for k in range(9) if k not in (i,j)]
  for a,row in enumerate(R[i,j]):
   for b in s.bits(row):
    edge+=1;supp=[R[i,k][a]&R[j,k][b] for k in others]
    if not all(supp):path+=1;continue
    remain=s.ALL^(ts[i][a]|ts[j][b])
    if any(not any(v&cm[k][c] for k,v in zip(others,supp)) for c in s.bits(remain)):
     cover+=1;continue
    if not s.affine_possible(ts,others,supp,remain):affine+=1
print(dict(initial_edges=edge,path_removed=path,coverage_additional=cover,affine_additional=affine,remaining=edge-path-cover-affine))
