PYTHON ?= python
WORKERS ?= 1
MULTISTART ?= 5
NPM = npm
ifeq ($(OS),Windows_NT)
NPM = npm.cmd
endif

.NOTPARALLEL:
.PHONY: setup data data-all fit fit-brca10 fit-brca29 fit-gc23 validation compare verify-parity report web-data web-build zip all
setup:
	$(PYTHON) -m pip install -e "analysis[dev]"

data:
	$(PYTHON) -m pdxmodel.data

data-all:
	$(PYTHON) -m pdxmodel.data --standard-cohorts

fit:
	$(PYTHON) -m pdxmodel.export

fit-brca10 fit-brca29 fit-gc23:
	$(PYTHON) -m pdxmodel.pipeline --cohort $(patsubst fit-%,%,$@) --fit-only --multistart $(MULTISTART)

validation:
	$(PYTHON) -m pdxmodel.pipeline --workers $(WORKERS) --multistart $(MULTISTART)

compare:
	$(PYTHON) -m pdxmodel.publication

verify-parity:
	$(NPM) --prefix web run test:parity

report:
	$(PYTHON) -m pdxmodel.texcompile

web-data:
	$(PYTHON) -m pdxmodel.deliverables web-data

web-build:
	$(NPM) --prefix web ci --no-audit --no-fund
	$(NPM) --prefix web run typecheck
	$(NPM) --prefix web run test:parity
	$(NPM) --prefix web run build

zip:
	$(PYTHON) -m pdxmodel.deliverables zip

all: setup data-all validation compare report web-data web-build zip

.PHONY: nirs precision
precision:
	$(PYTHON) -m pdxmodel.precision
	$(PYTHON) -m pdxmodel.publication

nirs:
	$(PYTHON) report/nirs_tables.py
	$(PYTHON) report/nirs_refs.py
	$(PYTHON) -c "from pdxmodel.texcompile import tectonic_binary; import subprocess; subprocess.run([str(tectonic_binary()), 'nirs_report.tex', '--keep-logs'], cwd='report', check=True)"
	$(PYTHON) report/nirs_docs.py
