{ test_l2_golden.pas -- the Pascal backend against the L2 golden vectors.

  Reads shared/golden-vectors/l2-kondo.dat (written by tools/make_golden.py from the Python
  oracle hf_kondo.py), recomputes every case with hf_kondo and compares number by number.
  Same quantities and the same tolerances as the Fortran test
  (backends/fortran/tests/test_l2_golden.f90), with eps = 2^-52:
    J:                TOL_ULP eps J
    splitting:        2 TOL_ULP eps sqrt(ndim) max(1, U, |eps_d|)
    g(l):             TOL_ULP eps sqrt(NRK) max(g, g0) bmax / beta(g0)
    L(g0 -> g1):      TOL_ULP eps sqrt(NQ) |L|
    T_K:              TOL_ULP eps T_K max(1, 1/g)
    g (Anderson):     TOL_ULP eps g

    test_l2_golden <path to l2-kondo.dat>
  Prints one line per case and "RESULT: PASS n/n worst <x> of the tolerance" or
  "RESULT: FAIL ..."; exit status 0 on PASS, 1 on FAIL.

  License: Apache-2.0. ASCII-only source. }

program test_l2_golden;

{$mode objfpc}{$H+}

uses
  SysUtils, Math, hf_ed, hf_mf, hf_kondo;

const
  TOL_ULP = 64.0;
  EPS = 2.220446049250313e-16;   { epsilon(1.0d0) }

var
  f: TextFile;
  path, name, magic: string;
  nrkRef, nqRef, nsw, nflow, nand, ic, i, loops, nl, ndimRef, ndim, nfail, ntot: LongInt;
  worst, eps_d, u, v, jRef, splitRef, g0, g1, slRef, tkRef, delta, d, gRef, t1Ref, t2Ref, g, bmax: Double;
  ls, gs: array[1..16] of Double;
  caseOk: Boolean;

procedure Cmp(got, ref, tol: Double; const what: string);
var
  r: Double;
begin
  r := Abs(got - ref) / tol;
  if r > worst then worst := r;
  if not (r <= 1.0) then
  begin
    caseOk := False;
    WriteLn('  differs  ', what, ' got ', got:24:16, ' ref ', ref:24:16, ' tol ', tol:10);
  end;
end;

procedure Report;
begin
  if caseOk then WriteLn('PASS  ', name)
  else
  begin
    nfail := nfail + 1;
    WriteLn('FAIL  ', name);
  end;
end;

begin
  if ParamCount >= 1 then path := ParamStr(1)
  else path := '../../shared/golden-vectors/l2-kondo.dat';
  if not FileExists(path) then
  begin
    WriteLn('RESULT: FAIL cannot open ', path);
    Halt(1);
  end;
  AssignFile(f, path);
  Reset(f);
  ReadLn(f, magic);
  if Trim(magic) <> 'HF-L2-GOLDEN 1' then
  begin
    WriteLn('RESULT: FAIL not an HF-L2-GOLDEN 1 file');
    Halt(1);
  end;
  ReadLn(f, nrkRef, nqRef);
  if (nrkRef <> NRK) or (nqRef <> NQ) then
  begin
    WriteLn('RESULT: FAIL step count or quadrature size differs from the golden file');
    Halt(1);
  end;
  nfail := 0;
  ntot := 0;
  worst := 0.0;

  { -- Schrieffer-Wolff ------------------------------------------------------------------ }
  ReadLn(f, nsw);
  for ic := 1 to nsw do
  begin
    ReadLn(f, name);
    name := Trim(name);
    ReadLn(f, eps_d, u, v);
    ReadLn(f, jRef, splitRef, ndimRef);
    ntot := ntot + 1;
    caseOk := True;
    Cmp(SwExchange(eps_d, u, v), jRef, TOL_ULP * EPS * jRef, 'J');
    g := TwoSiteSplitting(eps_d, u, v, ndim);
    if ndim <> ndimRef then
    begin
      caseOk := False;
      WriteLn('  sector dimension differs');
    end;
    Cmp(g, splitRef, 2.0 * TOL_ULP * EPS * Sqrt(ndimRef) * Max(Max(1.0, u), Abs(eps_d)), 'E_T-E_S');
    Report;
  end;

  { -- flow ------------------------------------------------------------------------------ }
  ReadLn(f, nflow);
  for ic := 1 to nflow do
  begin
    ReadLn(f, name);
    name := Trim(name);
    ReadLn(f, g0, loops, nl);
    for i := 1 to nl do Read(f, ls[i]);
    ReadLn(f);
    for i := 1 to nl do Read(f, gs[i]);
    ReadLn(f);
    ReadLn(f, g1, slRef);
    ReadLn(f, tkRef);
    ntot := ntot + 1;
    caseOk := True;
    for i := 1 to nl do
    begin
      bmax := Beta(gs[i], loops);
      if (loops = 2) and (gs[i] > 4.0 / 3.0) then bmax := 16.0 / 27.0;
      Cmp(FlowRK4(g0, ls[i], loops), gs[i],
          TOL_ULP * EPS * Sqrt(NRK) * Max(gs[i], g0) * bmax / Beta(g0, loops), 'g(l)');
    end;
    Cmp(ScalingLength(g0, g1, loops), slRef, TOL_ULP * EPS * Sqrt(NQ) * Abs(slRef), 'L(g0->g1)');
    Cmp(KondoTemperature(1.0, g0, loops), tkRef, TOL_ULP * EPS * tkRef * Max(1.0, 1.0 / g0), 'T_K');
    Report;
  end;

  { -- Anderson parameters ------------------------------------------------------------- }
  ReadLn(f, nand);
  for ic := 1 to nand do
  begin
    ReadLn(f, name);
    name := Trim(name);
    ReadLn(f, u, delta, d);
    ReadLn(f, gRef, t1Ref, t2Ref);
    ntot := ntot + 1;
    caseOk := True;
    g := AndersonCoupling(u, delta, d);
    Cmp(g, gRef, TOL_ULP * EPS * gRef, 'g');
    Cmp(KondoTemperature(d, g, 1), t1Ref, TOL_ULP * EPS * t1Ref * Max(1.0, 1.0 / gRef), 'T_K1');
    Cmp(KondoTemperature(d, g, 2), t2Ref, TOL_ULP * EPS * t2Ref * Max(1.0, 1.0 / gRef), 'T_K2');
    Report;
  end;
  CloseFile(f);

  if nfail = 0 then
    WriteLn('RESULT: PASS ', ntot, '/', ntot, ' worst ', worst:6:2, ' of the tolerance')
  else
  begin
    WriteLn('RESULT: FAIL ', ntot - nfail, '/', ntot);
    Halt(1);
  end;
end.
