PYTHON ?= python3
CC ?= cc
GRAPH ?= 1

.PHONY: check quick test lean sat all-sat seeds native drat-trim tabucol

check: test quick

test:
	$(PYTHON) -I -m unittest discover -s tests -v

quick:
	$(PYTHON) -I tools/verify_all.py --quick

lean:
	$(PYTHON) -I lean/check.py

sat:
	$(PYTHON) -I tools/verify_all.py --graph "$(GRAPH)"

all-sat:
	$(PYTHON) -I tools/verify_all.py --all

seeds:
	$(PYTHON) -I tools/fetch_inputs.py seeds

native: tabucol drat-trim

tabucol: tools/tabucol

tools/tabucol: tools/tabucol.c
	$(CC) -O3 -o $@ $<

drat-trim:
	$(PYTHON) -I tools/fetch_inputs.py drat-trim
	mkdir -p third_party/bin
	$(CC) -O2 -std=c99 -o third_party/bin/drat-trim third_party/downloads/drat-trim.c

.PHONY: example
example:
	$(PYTHON) -I tools/certify.py lean/g773/points.txt 0 0 3/2 --solvers cadical195 kissat404
