PYTHON ?= python3
.PHONY: test bench proof

test:
	OPENBLAS_NUM_THREADS=2 $(PYTHON) check.py ..
bench:
	OPENBLAS_NUM_THREADS=2 $(PYTHON) box.py ../puzzles.tsv > final_original.csv
	OPENBLAS_NUM_THREADS=2 $(PYTHON) box.py ../discovery/te3.tsv > final_te3.csv
	OPENBLAS_NUM_THREADS=2 $(PYTHON) box.py edges.tsv exact > edges_exact.csv
proof:
	mise exec -- lean -DwarningAsError=true BoxTransport.lean
