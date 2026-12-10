.PHONY: test proof
test:
	python3 closure.py
	python3 ideal.py
proof:
	@set -e; d=$$(mktemp -d); trap 'rm -rf "$$d"' EXIT; cp ../layers/Layers.lean Closure.lean "$$d"; cd "$$d"; lean --trust=0 -DwarningAsError=true -o Layers.olean Layers.lean; LEAN_PATH="$$PWD" lean --trust=0 -DwarningAsError=true -o Closure.olean Closure.lean; LEAN_PATH="$$PWD" leanchecker --fresh --verbose Closure
