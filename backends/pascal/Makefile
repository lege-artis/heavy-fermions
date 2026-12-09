# Makefile -- heavy-fermions Pascal backend (levels L0 .. L5). Requires fpc in PATH.
#   make test      build and run the golden tests against shared/golden-vectors
#   make test-l0   level L0 only (exact diagonalisation)
#   make test-l1   level L1 only (Hartree-Fock)
#   make test-l2   level L2 only (Schrieffer-Wolff, scaling, T_K)
#   make test-l3   level L3 only (numerical renormalisation group: thermodynamics, spectral function, SU(2))
#   make test-l4   level L4 only (periodic Anderson model, slave-boson mean field)
#   make test-l5   level L5 only (two Kondo impurities, RKKY, Doniach crossing)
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

$(BUILD)/test_l2_golden: src/hf_ed.pas src/hf_mf.pas src/hf_kondo.pas tests/test_l2_golden.pas
	mkdir -p $(BUILD)
	$(FPC) $(FPCFLAGS) tests/test_l2_golden.pas

test-l0: $(BUILD)/test_l0_golden
	./$(BUILD)/test_l0_golden $(GOLDEN)/l0-clusters.dat

test-l1: $(BUILD)/test_l1_golden
	./$(BUILD)/test_l1_golden $(GOLDEN)/l1-hartree-fock.dat

$(BUILD)/test_l3_golden: src/hf_ed.pas src/hf_nrg.pas tests/test_l3_golden.pas
	mkdir -p $(BUILD)
	$(FPC) $(FPCFLAGS) tests/test_l3_golden.pas

$(BUILD)/test_l3_spectral_golden: src/hf_ed.pas src/hf_nrg.pas tests/test_l3_spectral_golden.pas
	mkdir -p $(BUILD)
	$(FPC) $(FPCFLAGS) tests/test_l3_spectral_golden.pas

$(BUILD)/test_l3_su2_golden: src/hf_ed.pas src/hf_nrg.pas src/hf_nrg_su2.pas tests/test_l3_su2_golden.pas
	mkdir -p $(BUILD)
	$(FPC) $(FPCFLAGS) tests/test_l3_su2_golden.pas

test-l2: $(BUILD)/test_l2_golden
	./$(BUILD)/test_l2_golden $(GOLDEN)/l2-kondo.dat

test-l3: $(BUILD)/test_l3_golden $(BUILD)/test_l3_spectral_golden $(BUILD)/test_l3_su2_golden
	./$(BUILD)/test_l3_golden $(GOLDEN)/l3-nrg.dat
	./$(BUILD)/test_l3_spectral_golden $(GOLDEN)/l3-spectral.dat
	./$(BUILD)/test_l3_su2_golden $(GOLDEN)/l3-su2.dat

$(BUILD)/test_l4_golden: src/hf_pam.pas tests/test_l4_golden.pas
	mkdir -p $(BUILD)
	$(FPC) $(FPCFLAGS) tests/test_l4_golden.pas

test-l4: $(BUILD)/test_l4_golden
	./$(BUILD)/test_l4_golden $(GOLDEN)/l4-pam.dat

$(BUILD)/test_l5_golden: src/hf_ed.pas src/hf_two_imp.pas tests/test_l5_golden.pas
	mkdir -p $(BUILD)
	$(FPC) $(FPCFLAGS) tests/test_l5_golden.pas

test-l5: $(BUILD)/test_l5_golden
	./$(BUILD)/test_l5_golden $(GOLDEN)/l5-two-impurities.dat

test: test-l0 test-l1 test-l2 test-l3 test-l4 test-l5

clean:
	rm -rf $(BUILD)

.PHONY: test test-l0 test-l1 test-l2 test-l3 test-l4 test-l5 clean
