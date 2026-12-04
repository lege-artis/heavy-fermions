# Makefile -- heavy-fermions Fortran backend (levels L0 .. L3). Requires gfortran in PATH.
#   make test      build and run the golden tests against shared/golden-vectors
#   make test-l0   level L0 only (exact diagonalisation)
#   make test-l1   level L1 only (Hartree-Fock)
#   make test-l2   level L2 only (Schrieffer-Wolff, scaling, T_K)
#   make test-l3   level L3 only (numerical renormalisation group: thermodynamics, spectral function)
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

$(BUILD)/test_l2_golden: src/hf_ed.f90 src/hf_mf.f90 src/hf_kondo.f90 tests/test_l2_golden.f90
	mkdir -p $(BUILD)
	$(FC) $(FFLAGS) -J $(BUILD) -o $@ $^

test-l0: $(BUILD)/test_l0_golden
	./$(BUILD)/test_l0_golden $(GOLDEN)/l0-clusters.dat

test-l1: $(BUILD)/test_l1_golden
	./$(BUILD)/test_l1_golden $(GOLDEN)/l1-hartree-fock.dat

$(BUILD)/test_l3_golden: src/hf_ed.f90 src/hf_nrg.f90 tests/test_l3_golden.f90
	mkdir -p $(BUILD)
	$(FC) $(FFLAGS) -J $(BUILD) -o $@ $^

$(BUILD)/test_l3_spectral_golden: src/hf_ed.f90 src/hf_nrg.f90 tests/test_l3_spectral_golden.f90
	mkdir -p $(BUILD)
	$(FC) $(FFLAGS) -J $(BUILD) -o $@ $^

test-l2: $(BUILD)/test_l2_golden
	./$(BUILD)/test_l2_golden $(GOLDEN)/l2-kondo.dat

test-l3: $(BUILD)/test_l3_golden $(BUILD)/test_l3_spectral_golden
	./$(BUILD)/test_l3_golden $(GOLDEN)/l3-nrg.dat
	./$(BUILD)/test_l3_spectral_golden $(GOLDEN)/l3-spectral.dat

test: test-l0 test-l1 test-l2 test-l3

clean:
	rm -rf $(BUILD)

.PHONY: test test-l0 test-l1 test-l2 test-l3 clean
