PYTHON ?= python3
export MPLBACKEND := Agg
all:
	mkdir -p figures
	@set -e; for script in scripts/S[1-7]*.py; do $(PYTHON) $$script; done
	$(PYTHON) scripts/check.py
	$(PYTHON) scripts/legends.py > legends.md
	$(PYTHON) scripts/part_b/found_over_expected.py
	$(PYTHON) scripts/verify.py
