"""Reproducible small benchmark for Shtuka Sudoku. No search in experimental solver."""
import shtuka_sudoku as s
import csv,time,statistics
puzzles={f'Norvig hardest {i+1}':p for i,p in enumerate(s.PUZZLES[:11])}
puzzles.update({'AI Escargot':s.PUZZLES[11],'Everest (Inkala 2012)':s.PUZZLES[12],
'Platinum Blonde':'.......12........3..23..4....18....5.6..7.8.......9.....85.....9...4.5..47...6...',
'Golden Nugget':'.......39.....1..5..3.5.8....8.9...6.7...2...1..4.......9.8..5..2....6..4..7.....',
'Red Dwarf':'12.3....435....1....4........54..2..6...7.........8.9...31..5.......9.7.....6...8',
'coly013':'....9..5..1.....3...23..7....45...7.8.....2.......64...9..1.....8..6......54....7',
'tarx0134':'........8..3...4...9..2..6.....79.......612...6.5.2.7...8...5...1.....2.4.5.....3',
'Second flush':'120030000400001020005200100500400200000060070000003008050000900009070030000008006',
'SE 11.7 forum example':'98.7.....6.....7....7.5..8..4..3...2..6...5.......1.4...89..6......4..1......2..3',
'SE 10.4 forum example':'1.3..6..9.571.9..669.3..........589...9....67......42.36.5.1.7..71......9.5..761.',
'Tridagon example 1':'740058900908607500065940700087005000609800000450090000806000400000000003000080601',
'Tridagon example 2':'........1.....2.3...4.15.......346...47..8.1.6.31.78...78...1.63...8..744.67.138.'})
# Name the duplicate more informatively; do not count it twice.
puzzles.pop('Norvig hardest 6')
for i,p in enumerate('''4.....8.5.3..........7......2.....6.....8.4......1.......6.3.7.5..2.....1.4......
52...6.........7.13...........4..8..6......5...........418.........3..2...87.....
6.....8.3.4.7.................5.4.7.3..2.....1.6.......2.....5.....8.6......1....
48.3............71.2.......7.5....6....2..8.............1.76...3.....4......5....
....14....3....2...7..........9...3.6.1.............8.2.....1.4....5.6.....7.8...
......52..8.4......3...9...5.1...6..2..7........3.....6...1..........7.4.......3.
6.2.5.........3.4..........43...8....1....2........7..5..27...........81...6.....
.524.........7.1..............8.2...3.....6...9.5.....1.6.3...........897........
6.2.5.........4.3..........43...8....1....2........7..5..27...........81...6.....
.923.........8.1...........1.7.4...........658.........6.5.2...4.....7.....9.....'''.splitlines()[:5]):puzzles[f'Norvig top95 {i+1}']=p
assert len(set(p.replace('0','.') for p in puzzles.values()))==len(puzzles)
rows=[]
for name,p in puzzles.items():
 for mode in ('unary','pair','gf2','path','cover','hybrid'):
  t=time.perf_counter();status,initial,remaining,edges,gf2,steps=s.solve(p,mode);elapsed=time.perf_counter()-t
  rows.append(dict(name=name,puzzle=p,mode=mode,status=status,initial_templates=initial,remaining_templates=remaining,removed_pair_edges=edges,gf2_removed_templates=gf2,iterations=steps,seconds=elapsed))
 print(name, [(r['mode'],r['status'],r['iterations']) for r in rows[-6:]],flush=True)
with open('shtuka_results.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
for mode in ('unary','pair','gf2','path','cover','hybrid'):
 a=[r for r in rows if r['mode']==mode];print(mode,sum(r['status']=='SOLVED' for r in a),len(a),'median',statistics.median(r['seconds'] for r in a),'max',max(r['seconds'] for r in a), 'steps',sum(r['iterations'] for r in a))
