# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
TOOL ?= $(if $(wildcard ../WaterWaveDocs/build.jl),$(abspath ../WaterWaveDocs),$(error Set TOOL to the absolute path of WaterWaveDocs))
JULIA ?= julia
PYTHON ?= python3
export JULIA_LOAD_PATH := @:@stdlib
export OMP_NUM_THREADS = 1
export OPENBLAS_NUM_THREADS = 1
export JULIA_NUM_THREADS = 1
export MKL_NUM_THREADS = 1
export RAYON_NUM_THREADS = 1
PAGES = index tutorial-gauge tutorial-rating tutorial-bathymetry tutorial-overturning-curve fitting smoothing constraints losses levels geometry hydraulics
.NOTPARALLEL:
.PHONY: docs check measure figures tutorials test
docs check:
	$(JULIA) --startup-file=no -O0 --project="$(TOOL)" "$(TOOL)/build.jl" $@ $(PAGES)
tutorials:
	$(JULIA) --startup-file=no --project=. docs/examples/tut_gauge.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_rating.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_bathymetry.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_overturning_curve.jl
measure:
	$(JULIA) --startup-file=no --project=. docs/measure.jl
	$(MAKE) figures
figures:
	$(PYTHON) -B docs/plots/draw.py
	$(JULIA) --startup-file=no --project=. docs/plots/tutorials.jl "$(PYTHON)"
test:
	$(JULIA) --startup-file=no --project=test test/runtests.jl
