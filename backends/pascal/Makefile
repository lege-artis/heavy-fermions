# Makefile -- heavy-fermions Pascal backend (levels L0 and L1). Requires fpc in PATH.
#   make test      build and run both golden tests against shared/golden-vectors
#   make test-l0   level L0 only (exact diagonalisation)
#   make test-l1   level L1 only (Hartree-Fock)
#   make clean
FPC      ?= fpc
# Reference build flags (no perf flags): range, overflow, I/O checks, large stack;
# -B rebuilds the units every time (a stale .ppu would otherwise be linked).
FPCFLAGS ?= -B -O- -Cr -Co -Ci -Cs16777216 -Fusrc -FUbuild -FEbuild
BUILD    := build
GOLDEN   := ../../shared/golden-vectors

$(BUILD)/test_l0_golden: src/hf_ed.pas tests/test_l0_golden.pas
	mkdir -p $(BUILD)
	$(FPC) $(FPCFLAGS) tests/test_l0_golden.pas

$(BUILD)/test_l1_golden: src/hf_ed.pas src/hf_mf.pas tests/test_l1_golden.pas
	mkdir -p $(BUILD)
	$(FPC) $(FPCFLAGS) tests/test_l1_golden.pas

test-l0: $(BUILD)/test_l0_golden
	./$(BUILD)/test_l0_golden $(GOLDEN)/l0-clusters.dat

test-l1: $(BUILD)/test_l1_golden
	./$(BUILD)/test_l1_golden $(GOLDEN)/l1-hartree-fock.dat

test: test-l0 test-l1

clean:
	rm -rf $(BUILD)

.PHONY: test test-l0 test-l1 clean
