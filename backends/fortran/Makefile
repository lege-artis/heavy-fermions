# Makefile -- heavy-fermions Fortran backend (levels L0 and L1). Requires gfortran in PATH.
#   make test      build and run both golden tests against shared/golden-vectors
#   make test-l0   level L0 only (exact diagonalisation)
#   make test-l1   level L1 only (Hartree-Fock)
#   make clean
FC      ?= gfortran
FFLAGS  ?= -std=f2018 -pedantic -Wall -O2 -fcheck=bounds
BUILD   := build
GOLDEN  := ../../shared/golden-vectors

$(BUILD)/test_l0_golden: src/hf_ed.f90 tests/test_l0_golden.f90
	mkdir -p $(BUILD)
	$(FC) $(FFLAGS) -J $(BUILD) -o $@ $^

$(BUILD)/test_l1_golden: src/hf_ed.f90 src/hf_mf.f90 tests/test_l1_golden.f90
	mkdir -p $(BUILD)
	$(FC) $(FFLAGS) -J $(BUILD) -o $@ $^

test-l0: $(BUILD)/test_l0_golden
	./$(BUILD)/test_l0_golden $(GOLDEN)/l0-clusters.dat

test-l1: $(BUILD)/test_l1_golden
	./$(BUILD)/test_l1_golden $(GOLDEN)/l1-hartree-fock.dat

test: test-l0 test-l1

clean:
	rm -rf $(BUILD)

.PHONY: test test-l0 test-l1 clean
