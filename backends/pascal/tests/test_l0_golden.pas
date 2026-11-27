{ test_l0_golden.pas -- the Pascal backend against the L0 golden vectors.

  Reads shared/golden-vectors/l0-clusters.dat (written by tools/make_golden.py from the
  Python oracle), recomputes every case with hf_ed, and compares, number by number:
  ground-state energy and gap, the whole sector spectrum, <n_iu n_id>, <Sz_i Sz_j>, and
  the Green's function poles (count, positions, weights). Same tolerances as the
  Fortran test (backends/fortran/tests/test_l0_golden.f90):
    energies, gap, spectrum, pole positions:
        tol_e = TOL_ULP * eps * sqrt(ndim) * hnorm,         hnorm = max(1, max |E|)
    ground-state observables and pole weights:
        tol_v = TOL_ULP * eps * sqrt(ndim) * max(1, hnorm / gap)

    test_l0_golden <path to l0-clusters.dat>
  Prints one line per case and "RESULT: PASS n/n ..." or "RESULT: FAIL ..."; exit
  status 0 on PASS, 1 on FAIL.

  License: Apache-2.0. ASCII-only source. }

program test_l0_golden;

{$mode objfpc}{$H+}

uses
  SysUtils, Math, hf_ed;

const
  TOL_ULP = 64.0;
  EPS = 2.220446049250313e-16;   { epsilon(1.0d0) }

var
  f: TextFile;
  path, name, magic: string;
  m: THFModel;
  ncase, ic, nel, twosz, i, j, ndimRef, npoleRef, npole, nfail: LongInt;
  e0Ref, gapRef, e0, gap, worst, scale, tolE, tolV: Double;
  specRef, spectrum: TVec;
  polesRef, poles: TMat;
  doccRef, docc: TSiteVec;
  szszRef, szsz: TSiteMat;
  ok, caseOk: Boolean;

procedure Cmp(got, ref, tol: Double);
var
  r: Double;
begin
  r := Abs(got - ref) / tol;
  if r > worst then worst := r;
  if r > 1.0 then
  begin
    caseOk := False;
    WriteLn('  differs  ', name, ' got ', got:24:16, ' ref ', ref:24:16);
  end;
end;

begin
  if ParamCount >= 1 then path := ParamStr(1)
  else path := '../../shared/golden-vectors/l0-clusters.dat';
  if not FileExists(path) then
  begin
    WriteLn('RESULT: FAIL cannot open ', path);
    Halt(1);
  end;
  AssignFile(f, path);
  Reset(f);
  ReadLn(f, magic);
  if Trim(magic) <> 'HF-L0-GOLDEN 1' then
  begin
    WriteLn('RESULT: FAIL not an HF-L0-GOLDEN 1 file');
    Halt(1);
  end;
  ReadLn(f, ncase);
  nfail := 0;
  worst := 0.0;
  specRef := nil;
  polesRef := nil;
  for ic := 1 to ncase do
  begin
    ReadLn(f, name);
    name := Trim(name);
    ClearModel(m);
    ReadLn(f, m.nsite, nel, twosz);
    for i := 1 to m.nsite do
    begin
      for j := 1 to m.nsite do Read(f, m.h[i, j]);
      ReadLn(f);
    end;
    for i := 1 to m.nsite do Read(f, m.eps[i]);
    ReadLn(f);
    for i := 1 to m.nsite do Read(f, m.u[i]);
    ReadLn(f);
    ReadLn(f, e0Ref, gapRef);
    Read(f, ndimRef);
    SetLength(specRef, ndimRef + 1);
    for i := 1 to ndimRef do Read(f, specRef[i]);
    ReadLn(f);
    for i := 1 to MAX_SITE do
    begin
      doccRef[i] := 0.0;
      for j := 1 to MAX_SITE do szszRef[i, j] := 0.0;
    end;
    for i := 1 to m.nsite do Read(f, doccRef[i]);
    ReadLn(f);
    for i := 1 to m.nsite do
    begin
      for j := 1 to m.nsite do Read(f, szszRef[i, j]);
      ReadLn(f);
    end;
    ReadLn(f, npoleRef);
    SetLength(polesRef, npoleRef + 1, 3);
    for i := 1 to npoleRef do ReadLn(f, polesRef[i][1], polesRef[i][2]);

    GroundState(m, nel, twosz, e0, gap, spectrum, docc, szsz, poles, npole, ok);
    caseOk := ok and (Length(spectrum) - 1 = ndimRef) and (npole = npoleRef);
    scale := 1.0;
    for i := 1 to ndimRef do scale := Max(scale, Abs(specRef[i]));
    tolE := TOL_ULP * EPS * Sqrt(Max(ndimRef, 1)) * scale;
    tolV := TOL_ULP * EPS * Sqrt(Max(ndimRef, 1)) * Max(1.0, scale / gapRef);
    if caseOk then
    begin
      Cmp(e0, e0Ref, tolE);
      Cmp(gap, gapRef, tolE);
      for i := 1 to ndimRef do Cmp(spectrum[i], specRef[i], tolE);
      for i := 1 to m.nsite do
      begin
        Cmp(docc[i], doccRef[i], tolV);
        for j := 1 to m.nsite do Cmp(szsz[i, j], szszRef[i, j], tolV);
      end;
      for i := 1 to npoleRef do
      begin
        Cmp(poles[i][1], polesRef[i][1], tolE);
        Cmp(poles[i][2], polesRef[i][2], tolV);
      end;
    end;
    if caseOk then
      WriteLn('PASS  ', Format('%-30s', [name]), ndimRef:4, ' states', npole:3, ' poles')
    else
    begin
      nfail := nfail + 1;
      WriteLn('FAIL  ', Format('%-30s', [name]), ' ok=', ok, ' ndim=', Length(spectrum) - 1, ' npole=', npole);
    end;
  end;
  CloseFile(f);
  if nfail = 0 then
    WriteLn('RESULT: PASS ', ncase, '/', ncase, ' worst ', worst:6:2, ' of the tolerance')
  else
  begin
    WriteLn('RESULT: FAIL ', ncase - nfail, '/', ncase);
    Halt(1);
  end;
end.
