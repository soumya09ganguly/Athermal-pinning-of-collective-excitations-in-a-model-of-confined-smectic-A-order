PYTHON ?= .venv/bin/python
.PHONY: verify doctor build check benchmark replot tables stage1 motion movies pinning test
verify doctor build check benchmark replot tables stage1 motion movies:
	$(PYTHON) -B workflow/run.py $@
pinning:
	$(PYTHON) -B workflow/run.py pinning --mode spectrum
test:
	$(PYTHON) -B -m unittest discover -s tests -v
