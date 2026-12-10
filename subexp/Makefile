.PHONY: test proof clean

test:
	python3 check.py
	python3 check_general.py

proof:
	lean --trust=0 -DwarningAsError=true -o Subexp.olean Subexp.lean
	LEAN_PATH="$$PWD" leanchecker --fresh Subexp

clean:
	rm -f Subexp.olean Subexp.ilean
	rm -rf __pycache__
