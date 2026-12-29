# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
TOOL ?= $(if $(wildcard ../WaterWaveDocs/build.jl),$(abspath ../WaterWaveDocs),$(if $(wildcard $(HOME)/workspace/WaterWaveLab/WaterWaveDocs/build.jl),$(abspath $(HOME)/workspace/WaterWaveLab/WaterWaveDocs),$(error Set TOOL to the absolute path of WaterWaveDocs)))
JULIA ?= julia
PYTHON ?= python3
# Use the public house style shipped with the time stepper dependency.
HOUSE_STYLE ?= $(shell $(JULIA) --startup-file=no --project=. -e 'using WaveTimeSteppers; print(pkgdir(WaveTimeSteppers, "docs", "plots"))')
export JULIA_LOAD_PATH := @:@stdlib
export OMP_NUM_THREADS = 1
export OPENBLAS_NUM_THREADS = 1
export MKL_NUM_THREADS = 1
export JULIA_NUM_THREADS = 1
export RAYON_NUM_THREADS = 1
PAGES = index models tutorial-wave tutorial-cutoff tutorial-crossing tutorial-precision conventions line plane subsurface time evidence problems reference
.NOTPARALLEL:
.PHONY: docs check tutorials figures test
docs check:
	$(JULIA) --startup-file=no -O0 --project="$(TOOL)" "$(TOOL)/build.jl" $@ $(PAGES)
tutorials:
	$(JULIA) --startup-file=no --project=. docs/examples/tut_wave.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_cutoff.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_crossing.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_precision.jl
figures:
	$(PYTHON) -B docs/plots/draw.py
	$(JULIA) --startup-file=no -O1 --project=. docs/plots/trajectories.jl
	PYTHONPATH="$(HOUSE_STYLE):$$PYTHONPATH" $(PYTHON) -B docs/plots/tutorials.py
test:
	$(JULIA) --startup-file=no --project=test -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate(); include(joinpath(pwd(), "test", "runtests.jl"))'
