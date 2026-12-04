{ test_l4_golden.pas -- the Pascal backend against the L4 golden vectors.

  Reads shared/golden-vectors/l4-pam.dat (written by tools/make_golden.py from the Python oracle
  hf_pam.py), solves every case with hf_pam and compares nine numbers per case: r, eps_f~, mu,
  lambda, n_f, T*, m*/m, the direct and the indirect gap. Same quantities and the same tolerances
  as the Fortran test (backends/fortran/tests/test_l4_golden.f90): the relative tolerance stored
  with each number in the golden file (doctrine C2; measured by the generator from the
  conditioning of the saddle point, floored at 64 eps).

    test_l4_golden <path to l4-pam.dat>
  Prints one line per case and "RESULT: PASS n/n worst <x> of the tolerance" or "RESULT: FAIL ...";
  exit status 0 on PASS, 1 on FAIL.

  License: Apache-2.0. ASCII-only source. }

program test_l4_golden;

{$mode objfpc}{$H+}

uses
  SysUtils, hf_pam;

const
  NQUANT = 9;
  QNAME: array[1..NQUANT] of string = ('r', 'eps_f~', 'mu', 'lambda', 'n_f', 'T*', 'm*/m',
    'gap_direct', 'gap_indirect');

var
  f: TextFile;
  path, name, magic: string;
  ncase, nq, ic, i, nfail: LongInt;
  worst, ratio, eps_f, v, n, r, ef, mu, lam, nf, nc, vt, ts, direct, indirect: Double;
  ref, tol, got: array[1..NQUANT] of Double;
  caseOk: Boolean;

begin
  if ParamCount >= 1 then path := ParamStr(1)
  else path := '../../shared/golden-vectors/l4-pam.dat';
  if not FileExists(path) then
  begin
    WriteLn('RESULT: FAIL cannot open ', path);
    Halt(1);
  end;
  AssignFile(f, path);
  Reset(f);
  ReadLn(f, magic);
  if Trim(magic) <> 'HF-L4-GOLDEN 1' then
  begin
    WriteLn('RESULT: FAIL not an HF-L4-GOLDEN 1 file');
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
    ReadLn(f, eps_f, v, n);
    for i := 1 to NQUANT do Read(f, ref[i]);
    ReadLn(f);
    for i := 1 to NQUANT do Read(f, tol[i]);
    ReadLn(f);
    PamSolve(eps_f, v, n, 1.0, r, ef, mu, lam, nf, nc, vt, ts);
    PamGaps(ef, vt, 1.0, direct, indirect);
    got[1] := r;
    got[2] := ef;
    got[3] := mu;
    got[4] := lam;
    got[5] := nf;
    got[6] := ts;
    got[7] := PamMassRatio(ts, vt);
    got[8] := direct;
    got[9] := indirect;
    caseOk := True;
    for i := 1 to NQUANT do
    begin
      ratio := Abs(got[i] - ref[i]) / (tol[i] * Abs(ref[i]));
      if ratio > worst then worst := ratio;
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
  CloseFile(f);
  if nfail = 0 then
    WriteLn('RESULT: PASS ', ncase, '/', ncase, ' worst ', worst:6:3, ' of the tolerance')
  else
  begin
    WriteLn('RESULT: FAIL ', ncase - nfail, '/', ncase);
    Halt(1);
  end;
end.
