{ test_l3_spectral_golden.pas -- the Pascal backend against the L3 spectral golden vectors.

  Reads shared/golden-vectors/l3-spectral.dat (tools/make_golden.py, write_l3_spectral, from the Python oracle
  hf_nrg.py with dynamics), reruns every case with unit hf_nrg and compares step by step, line for line with
  backends/fortran/tests/test_l3_spectral_golden.f90: the ground multiplet's size exactly; n_d (tol_nd); window
  weights and moments, and the total weight (tol_w); A at the case's frequencies (tol_a, relative).

    test_l3_spectral_golden <path to l3-spectral.dat>
  Prints one line per case and "RESULT: PASS n/n worst <x> of the tolerance" or "RESULT: FAIL ...";
  exit code 0 on PASS, 1 on FAIL.

  License: Apache-2.0. ASCII-only source. }

program test_l3_spectral_golden;

{$mode objfpc}{$H+}

uses
  SysUtils, hf_ed, hf_nrg;

var
  f: TextFile;
  path, name, magic: string;
  ncase, nfreq, ic, nmax, cap, n, nref, gref, i, nfail, ntot, np: LongInt;
  x0, b, eps_d, u, gamma, lam, emax, tolW, tolNd, tolA, ndRef, wtotRef, w0, aRef, worst, s: Double;
  wref: array[1..4] of Double;
  nd, om, wt: TVec;
  wsum: TMat;
  ground: TIntArr;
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
    WriteLn('  differs  ', what, ' got ', got:24, ' ref ', ref:24, ' tol ', tol:10);
  end;
end;

begin
  if ParamCount < 1 then path := '../../shared/golden-vectors/l3-spectral.dat' else path := ParamStr(1);
  if not FileExists(path) then
  begin
    WriteLn('RESULT: FAIL cannot open ', path);
    Halt(1);
  end;
  AssignFile(f, path);
  Reset(f);
  ReadLn(f, magic);
  if Trim(magic) <> 'HF-L3S-GOLDEN 1' then
  begin
    WriteLn('RESULT: FAIL not an HF-L3S-GOLDEN 1 file');
    Halt(1);
  end;
  ReadLn(f, ncase, nfreq, x0, b);
  if (x0 <> X_WINDOW) or (b <> B_BROAD) then
  begin
    WriteLn('RESULT: FAIL window or broadening differs from the golden file');
    Halt(1);
  end;
  nfail := 0;
  ntot := 0;
  worst := 0.0;
  for ic := 1 to ncase do
  begin
    ReadLn(f, name);
    name := Trim(name);
    ReadLn(f, eps_d, u, gamma, lam, nmax, emax, cap);
    ReadLn(f, tolW, tolNd, tolA);
    NrgSpectral(eps_d, u, gamma, lam, nmax, emax, cap, ground, nd, wsum, om, wt, np);
    Inc(ntot);
    caseOk := True;
    for n := 0 to nmax do
    begin
      Read(f, nref, gref, ndRef);
      for i := 1 to 4 do Read(f, wref[i]);
      ReadLn(f);
      if (nref <> n) or (ground[n] <> gref) then
      begin
        caseOk := False;
        WriteLn('  step ', n, ': ground multiplet ', ground[n], ' ref ', gref);
      end;
      Cmp(nd[n], ndRef, tolNd, 'n_d');
      for i := 1 to 4 do Cmp(wsum[i][n], wref[i], tolW, 'window');
    end;
    ReadLn(f, wtotRef);
    s := 0.0;
    for i := 1 to np do s := s + wt[i];
    Cmp(s, wtotRef, tolW, 'W_total');
    for i := 1 to nfreq do
    begin
      ReadLn(f, w0, aRef);
      Cmp(ASmoothed(np, om, wt, w0, lam, B_BROAD), aRef, tolA * Abs(aRef), 'A');
    end;
    if caseOk then WriteLn('PASS  ', name)
    else
    begin
      Inc(nfail);
      WriteLn('FAIL  ', name);
    end;
  end;
  CloseFile(f);
  if nfail = 0 then
    WriteLn('RESULT: PASS ', ntot, '/', ntot, ' worst ', worst:6:3, ' of the tolerance')
  else
  begin
    WriteLn('RESULT: FAIL ', ntot - nfail, '/', ntot);
    Halt(1);
  end;
end.
