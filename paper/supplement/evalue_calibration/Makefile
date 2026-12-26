# Redraw figures S1 to S7 and legends.md from tables/. No network, no kmerseek binary.
# Needs Python 3.10 or newer with matplotlib, pandas and numpy: make PYTHON=/path/to/python
PYTHON ?= python3
SCRIPTS := $(sort $(wildcard scripts/S?_*.py))

.PHONY: all test
all:
	set -e; for s in $(SCRIPTS); do $(PYTHON) -B $$s; done
	$(PYTHON) -B scripts/legends.py

test:
	cd scripts/part_b && $(PYTHON) -B -m pytest -q -p no:cacheprovider
