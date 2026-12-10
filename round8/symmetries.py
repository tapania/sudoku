"""Fresh isomorphic versions of heldout puzzles, fixed seed; no training."""
from pathlib import Path
from random import Random
R=Random(519264);root=Path(__file__).parent;out=root/'symhold';out.mkdir(exist_ok=True)
def perm():
 b=list(range(3));R.shuffle(b);q=[]
 for i in b:
  a=list(range(3));R.shuffle(a);q.extend(3*i+j for j in a)
 return q
for f in sorted((root/'heldout').iterdir()):
 words=[]
 for s in f.read_text().splitlines():
  a=perm();b=perm();ds=list('123456789');R.shuffle(ds);tr=str.maketrans('123456789',''.join(ds));p=''.join(s[9*r+c] for r in a for c in b).translate(tr)
  if R.randrange(2):p=''.join(p[9*c+r] for r in range(9) for c in range(9))
  words.append(p)
 (out/f.name).write_text('\n'.join(words)+'\n')
