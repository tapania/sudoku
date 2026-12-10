#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
td=$(realpath "$1"); project=$(realpath "$2"); cd "$here"
clang++ -O3 -march=native -std=c++17 -DNDEBUG -flto -I"$td/src" -c "$td/src/solver_dpll_triad_simd.cc" -o tdoku.o
clang++ -O3 -march=native -std=c++17 -DNDEBUG -flto -I"$td/src" -c "$td/src/util.cc" -o util.o
unzip -oq "$td/data.zip"
python3 - "$project" <<'PY'
import random,pathlib,sys
p=pathlib.Path('.');s=p/'sample';s.mkdir(exist_ok=True)
for i in range(9):
 f=next((p/'data').glob(f'puzzles{i}_*')); lines=[l.strip() for l in f.open() if l.strip() and not l.startswith('#')]; assert all(len(l)==81 for l in lines); cap=10000 if i in (0,1,2,7,8) else 3000
 a=random.Random(310+i).sample(lines,min(cap,len(lines)));(s/f.name).write_text('\n'.join(a)+'\n')
for name,src in [('original','puzzles.tsv'),('te3','discovery/te3.tsv')]:
 a=pathlib.Path(sys.argv[1],src).read_text().splitlines();(s/name).write_text('\n'.join(x.split('\t')[1] for x in a)+'\n')
PY
for mode in original direct; do
 clang -O3 -march=native -flto -c "fast9_${mode}.c" -o fast9.o
 clang++ -O3 -march=native -flto -fuse-ld=lld -std=c++17 -I"$td/include" compare.cc fast9.o tdoku.o util.o -o compare
 out=results.csv; if [[ $mode == direct ]]; then out=direct.csv; fi
 printf 'corpus,solver,limit,puzzles,zero,one,two,median_us,min_us,max_us,nodes,checksum\n' > "$out"
 for f in sample/*; do for k in 1 2; do taskset -c "${CPU:-2}" ./compare "$f" 3 "$k" | sed "s/^/$(basename "$f"),/" | tee -a "$out"; done; done
done
