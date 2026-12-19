PYTHON_BASE ?= python3.13
VENV        := .venv
PY          := $(VENV)/bin/python
WORKERS     ?= 6

.PHONY: venv test fast-test all campaigns figures numbers export fig1 fig2 fig3 fig4

venv:
	$(PYTHON_BASE) -m venv $(VENV)
	$(PY) -m pip install --upgrade pip
	$(PY) -m pip install -r requirements.txt
	$(PY) -m pip install -e .

test:
	$(PY) -m pytest

fast-test:
	$(PY) -m pytest -m "not slow"

campaigns:
	$(PY) -W ignore campaigns/boundaries.py
	$(PY) -W ignore campaigns/kerr_capture.py
	$(PY) -W ignore campaigns/dipole_response.py
	$(PY) -W ignore campaigns/hills_galaxy.py --workers $(WORKERS)
	$(PY) -W ignore campaigns/validation.py

fig1 fig2 fig3 fig4:
	cd figures && "$(abspath $(PY))" $@.py

figures: fig1 fig2 fig3 fig4

numbers:
	$(PY) campaigns/collect_numbers.py

export:
	@test -n "$(DEST)" || (echo "usage: make export DEST=<manuscript figure directory>"; exit 1)
	$(PY) figures/export.py $(DEST)

all: campaigns
	$(MAKE) figures numbers
