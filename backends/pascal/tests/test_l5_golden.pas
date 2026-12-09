{ test_l5_golden.pas -- the Pascal backend against the L5 golden vectors.

  Reads shared/golden-vectors/l5-two-impurities.dat (written by tools/make_golden.py from the Python oracle
  hf_two_imp.py), solves every case with hf_two_imp and compares six numbers per case: the ground-state energy,
  its spin (exactly), <S_1 . S_2>, the lowest singlet and triplet levels and J_RKKY; then the Doniach crossings on
  both real branches of Lambert's W. Same quantities and the same tolerances as the Fortran test
  (backends/fortran/tests/test_l5_golden.f90): the relative tolerance stored with each number in the golden file
  (doctrine C2; see write_l5 in tools/make_golden.py).

    test_l5_golden <path to l5-two-impurities.dat>
  Prints one line per case and "RESULT: PASS n/n worst <x> of the tolerance" or "RESULT: FAIL ...";
  exit status 0 on PASS, 1 on FAIL.

  License: Apache-2.0. ASCII-only source. }

program test_l5_golden;

{$mode objfpc}{$H+}

uses
  SysUtils, hf_two_imp;

const
  NQUANT = 6;
  QNAME: array[1..NQUANT] of string = ('e0', 'spin', 's1s2', 'e_singlet', 'e_triplet', 'j_rkky');

var
  f: TextFile;
  path, name, magic: string;
  ncase, nq, ic, i, nfail, nchain, r1, r2, spin, ndon, ntot: LongInt;
  worst, ratio, t, jk, e0, s1s2, es, et, c, g: Double;
  ref, tol, got: array[1..NQUANT] of Double;
  gref, gtol: array[1..2] of Double;
  caseOk: Boolean;

begin
  if ParamCount >= 1 then path := ParamStr(1)
  else path := '../../shared/golden-vectors/l5-two-impurities.dat';
  if not FileExists(path) then
  begin
    WriteLn('RESULT: FAIL cannot open ', path);
    Halt(1);
  end;
  AssignFile(f, path);
  Reset(f);
  ReadLn(f, magic);
  if Trim(magic) <> 'HF-L5-GOLDEN 1' then
  begin
    WriteLn('RESULT: FAIL not an HF-L5-GOLDEN 1 file');
    Halt(1);
  end;
  ReadLn(f, ncase, nq);
  if nq <> NQUANT then
  begin
    WriteLn('RESULT: FAIL the golden file carries a different set of quantities');
    Halt(1);
  end;
  nfail := 0;
  worst := 0.0;
  for ic := 1 to ncase do
  begin
    ReadLn(f, name);
    ReadLn(f, nchain, r1, r2, t, jk);
    for i := 1 to NQUANT do Read(f, ref[i]);
    ReadLn(f);
    for i := 1 to NQUANT do Read(f, tol[i]);
    ReadLn(f);
    TiTwoImpurity(nchain, t, jk, r1, r2, e0, spin, s1s2, es, et);
    got[1] := e0;
    got[2] := spin;
    got[3] := s1s2;
    got[4] := es;
    got[5] := et;
    got[6] := TiRkkyChain(nchain, t, jk, r1, r2);
    caseOk := True;
    for i := 1 to NQUANT do
    begin
      if i = 2 then
      begin
        if Round(ref[2]) = spin then ratio := 0.0 else ratio := 2.0;
      end
      else
      begin
        ratio := Abs(got[i] - ref[i]) / (tol[i] * Abs(ref[i]));
        if ratio > worst then worst := ratio;
      end;
      if not (ratio <= 1.0) then
      begin
        caseOk := False;
        WriteLn('  differs  ', QNAME[i], ' got ', got[i]:24:16, ' ref ', ref[i]:24:16, ' tol_rel ', tol[i]:10);
      end;
    end;
    if caseOk then WriteLn('PASS  ', Trim(name))
    else
    begin
      nfail := nfail + 1;
      WriteLn('FAIL  ', Trim(name));
    end;
  end;
  ReadLn(f, ndon);
  for ic := 1 to ndon do
  begin
    ReadLn(f, c, gref[1], gref[2], gtol[1], gtol[2]);
    caseOk := True;
    for i := 1 to 2 do
    begin
      g := TiDoniachCrossing(c, i - 2);
      ratio := Abs(g - gref[i]) / (gtol[i] * Abs(gref[i]));
      if ratio > worst then worst := ratio;
      if not (ratio <= 1.0) then
      begin
        caseOk := False;
        WriteLn('  differs  g_c branch ', i - 2, ' got ', g:24:16, ' ref ', gref[i]:24:16);
      end;
    end;
    if caseOk then WriteLn('PASS  doniach c = ', c:10)
    else
    begin
      nfail := nfail + 1;
      WriteLn('FAIL  doniach c = ', c:10);
    end;
  end;
  CloseFile(f);
  ntot := ncase + ndon;
  if nfail = 0 then
    WriteLn('RESULT: PASS ', ntot, '/', ntot, ' worst ', worst:6:3, ' of the tolerance')
  else
  begin
    WriteLn('RESULT: FAIL ', ntot - nfail, '/', ntot);
    Halt(1);
  end;
end.
