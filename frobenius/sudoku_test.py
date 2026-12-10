import sys,csv,time
from pathlib import Path
from frobenius import *
root=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(root/"legacy"),str(root)]
from shtuka_sudoku import init,unary,ALL

def run(paths):
    w=csv.writer(sys.stdout);w.writerow(['name','parity','seconds','row_ops','quotient_rank','odd_cancels','initial_terms','residual_terms','residual_rank','high_terms'])
    for path in paths:
        for line in open(path):
            name,p=line.strip().split('\t');start=perf_counter();a,st,r,h=solve_parity(unary(init(p)),ALL);w.writerow([name,'STALL' if a is None else a,perf_counter()-start,*st,r,h]);sys.stdout.flush()
if __name__=='__main__':run(sys.argv[1:])
