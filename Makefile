PYTHON ?= python3
PY = $(PYTHON) -B
export PYTHONDONTWRITEBYTECODE := 1
export PYTHONUTF8 := 1
export MPLBACKEND := Agg
export OPENBLAS_NUM_THREADS := 1
export OMP_NUM_THREADS := 1
.PHONY: review manifest replay paper supplement preview figures numeric viewers index refresh

review: manifest
	$(PY) scripts/review.py
	$(PY) scripts/index.py

manifest:
	$(PY) scripts/manifest.py

replay:
	$(PY) verification/verify.py

paper:
	$(PY) scripts/build.py paper

supplement:
	$(PY) scripts/build.py supplement

preview:
	$(PY) scripts/preview.py

figures:
	$(PY) scripts/build.py figures

numeric:
	$(PY) verification/code/check_numerical.py
	$(PY) verification/code/samples.py
	$(PY) verification/code/rim.py
	$(PY) verification/code/cylinder.py
	$(PY) verification/code/continuation_figures.py

viewers:
	node verification/code/check_helix.js
	node verification/code/check_fibers.js
	node verification/code/check_bisectors.js
	node verification/code/check_three.js

index: paper
	$(PY) scripts/index.py --source --write

refresh:
	$(PY) scripts/manifest.py --refresh
