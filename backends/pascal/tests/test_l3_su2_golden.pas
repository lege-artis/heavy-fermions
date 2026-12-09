{ test_l3_su2_golden.pas -- the Pascal backend against the L3 golden vectors of the SU(2) iteration.
  Transformed from test_l3_golden.pas.

  Reads shared/golden-vectors/l3-su2.dat (written by tools/make_golden.py from the Python oracle
  hf_nrg_su2.py), reruns every case with unit hf_nrg_su2 and compares step by step, line for line with
  backends/fortran/tests/test_l3_su2_golden.f90:
    nmult, nstates, nkept   exactly (multiplets of H_n, its states, multiplets kept);
    E_1 .. E_nlow    tol_e (absolute);  T chi_imp(n): tol_c (absolute);  T_K: tol_tk (relative) and whether it
                     exists.
  The tolerances are in the file, measured by the generator (64 times the largest change under the rounding
  model of hf_nrg.ROUNDING_NOISE; doctrine C2).

    test_l3_su2_golden <path to l3-su2.dat>
  Prints one line per case and "RESULT: PASS n/n worst <x> of the tolerance" or "RESULT: FAIL ...";
  exit code 0 on PASS, 1 on FAIL.

  License: Apache-2.0. ASCII-only source. }

program test_l3_su2_golden;

{$mode objfpc}{$H+}

uses
  SysUtils, hf_ed, hf_nrg, hf_nrg_su2;

var
  f: TextFile;
  path, name, magic: string;
  version, ncase, nlow, ic, nmax, cap, n, nref, nmRef, nsRef, nkRef, hasTk, i, nfail, ntot: LongInt;
  eps_d, u, gamma, lam, emax, tolE, tolC, tolTk, tcRef, tkRef, tk, worst: Double;
  t, tc, elRef: TVec;
  el: TMat;
  nm, ns, nk: TIntArr;
  caseOk, ok: Boolean;

procedure Cmp(got, ref, tol: Double; const what: string);
var
  r: Double;
begin
  r := Abs(got - ref) / tol;
  if r > worst then worst := r;
  if not (r <= 1.0) then
  begin
    caseOk := False;
    WriteLn('  differs  ', what, ' got ', got:24, ' ref ', ref:24, ' tol ', tol:10);
  end;
end;

begin
  if ParamCount < 1 then path := '../../shared/golden-vectors/l3-su2.dat' else path := ParamStr(1);
  if not FileExists(path) then
  begin
    WriteLn('RESULT: FAIL cannot open ', path);
    Halt(1);
  end;
  AssignFile(f, path);
  Reset(f);
  ReadLn(f, magic);
  if Trim(magic) <> 'HF-L3SU2-GOLDEN 1' then
  begin
    WriteLn('RESULT: FAIL not an HF-L3SU2-GOLDEN 1 file');
    Halt(1);
  end;
  version := 1;
  ReadLn(f, ncase, nlow, cap);
  SetLength(elRef, nlow + 1);
  nfail := 0;
  ntot := 0;
  worst := 0.0;
  for ic := 1 to ncase do
  begin
    ReadLn(f, name);
    name := Trim(name);
    ReadLn(f, eps_d, u, gamma, lam, nmax, emax);
    ReadLn(f, tolE, tolC, tolTk);
    ImpuritySusceptibilitySU2(eps_d, u, gamma, lam, nmax, emax, cap, nlow, t, tc, el, nm, ns, nk, tk, ok);
    Inc(ntot);
    caseOk := True;
    for n := 0 to nmax do
    begin
      Read(f, nref, nmRef, nsRef, nkRef, tcRef);
      for i := 1 to nlow do Read(f, elRef[i]);
      ReadLn(f);
      if (nref <> n) or (nm[n] <> nmRef) or (ns[n] <> nsRef) or (nk[n] <> nkRef) then
      begin
        caseOk := False;
        WriteLn('  step ', n, ': nmult, nstates, nkept ', nm[n], ' ', ns[n], ' ', nk[n], ' ref ', nmRef, ' ', nsRef, ' ', nkRef);
      end;
      for i := 1 to nlow do Cmp(el[i][n], elRef[i], tolE, 'E');
      Cmp(tc[n], tcRef, tolC, 'T chi_imp');
    end;
    ReadLn(f, hasTk, tkRef);
    if ok <> (hasTk = 1) then
    begin
      caseOk := False;
      WriteLn('  T_K: crossing found differs');
    end
    else if ok then
      Cmp(tk, tkRef, tolTk * tkRef, 'T_K');
    if caseOk then WriteLn('PASS  ', name)
    else
    begin
      Inc(nfail);
      WriteLn('FAIL  ', name);
    end;
  end;
  CloseFile(f);
  if version <> 1 then Halt(1);
  if nfail = 0 then
    WriteLn('RESULT: PASS ', ntot, '/', ntot, ' worst ', worst:6:3, ' of the tolerance')
  else
  begin
    WriteLn('RESULT: FAIL ', ntot - nfail, '/', ntot);
    Halt(1);
  end;
end.
