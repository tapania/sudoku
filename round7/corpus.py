from pathlib import Path
root=Path(__file__).resolve().parents[1]
def lines(name):
    p=root/'round2'/'sample'/name
    if p.exists():return [s for s in p.read_text().splitlines() if len(s)==81]
    p=root/('puzzles.tsv' if name=='original' else 'discovery/te3.tsv')
    return [s.split('\t')[1] for s in p.read_text().splitlines() if len(s.split('\t'))>1 and len(s.split('\t')[1])==81]
