{ test_l1_golden.pas -- the Pascal backend against the L1 golden vectors.

  Reads shared/golden-vectors/l1-hartree-fock.dat (written by tools/make_golden.py from
  the Python oracle hf_mf.py), recomputes every case with hf_mf (and, for the exact
  energies of the discrete baths, hf_ed of level L0), and compares number by number.
  Same quantities and the same tolerances as the Fortran test
  (backends/fortran/tests/test_l1_golden.f90), with eps = 2^-52 and sq = sqrt(NQ):
    F(E):            TOL_ULP eps sq
    U_c:             TOL_ULP eps sq U_c
    n_up, n_dn:      tol_n = TOL_ULP eps sq kappa,  kappa = max(1, U/Delta) / min(1, gp)
    s (relative):    tol_s = TOL_ULP eps max(1, |ln s|) + Z U tol_n / s
    Z (relative):    2 tol_s + TOL_ULP eps
    rho:             (1/(pi Delta)) (8 TOL_ULP eps + U tol_n / Delta)
    discrete n:      TOL_ULP eps sqrt(L) hn / min(1, fgap) * max(1, U) / min(1, gp)
    discrete E_HF:   TOL_ULP eps sqrt(L) hn max(1, U)
    exact energy:    TOL_ULP eps sqrt(ndim) max(1, |E|, U L)
    with hn = max(1, U, max_i |eps_i| + sum_j |h_ij|).

    test_l1_golden <path to l1-hartree-fock.dat>
  Prints one line per case and "RESULT: PASS n/n worst <x> of the tolerance" or
  "RESULT: FAIL ..."; exit status 0 on PASS, 1 on FAIL.

  License: Apache-2.0. ASCII-only source. }

program test_l1_golden;

{$mode objfpc}{$H+}

uses
  SysUtils, Math, hf_ed, hf_mf;

const
  TOL_ULP = 64.0;
  EPS = 2.220446049250313e-16;   { epsilon(1.0d0) }
  PI_ = 3.141592653589793238462643383279502884;

var
  f: TextFile;
  path, name, magic: string;
  version, nqRef, nscanRef, ne, nw, ncont, ndisc, ic, i, j, k, nrootRef, nroot, nfail, ntot, ndimRef: LongInt;
  elev, wfac, fRef: array of Double;
  eps_d, u, delta, d, ucRef, sq, worst, kappa, tolN, tolS, tolRho, tolE, hn, rowsum: Double;
  rUp, rDn, rGp, rE, rFgap: array[1..MAX_ROOT] of Double;
  rB: array[1..MAX_ROOT, 1..8] of Double;
  rRho: array[1..MAX_ROOT, 1..10] of Double;
  x: TRoots;
  b: TBound;
  levSpin: array[1..2] of Double;
  nUp, eExRef, eHf, scale: Double;
  p: THFProblem;
  m: THFModel;
  sec: THFSector;
  ok, caseOk: Boolean;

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
  else path := '../../shared/golden-vectors/l1-hartree-fock.dat';
  if not FileExists(path) then
  begin
    WriteLn('RESULT: FAIL cannot open ', path);
    Halt(1);
  end;
  AssignFile(f, path);
  Reset(f);
  ReadLn(f, magic);
  if Trim(magic) <> 'HF-L1-GOLDEN 1' then
  begin
    WriteLn('RESULT: FAIL not an HF-L1-GOLDEN 1 file');
    Halt(1);
  end;
  ReadLn(f, nqRef, nscanRef);
  if (nqRef <> NQ) or (nscanRef <> NSCAN) then
  begin
    WriteLn('RESULT: FAIL quadrature or scan size differs from the golden file');
    Halt(1);
  end;
  Read(f, ne);
  SetLength(elev, ne + 1);
  SetLength(fRef, ne + 1);
  for i := 1 to ne do Read(f, elev[i]);
  ReadLn(f);
  Read(f, nw);
  SetLength(wfac, nw + 1);
  for i := 1 to nw do Read(f, wfac[i]);
  ReadLn(f);

  sq := Sqrt(NQ);
  nfail := 0;
  ntot := 0;
  worst := 0.0;

  { -- continuum baths ---------------------------------------------------------------- }
  ReadLn(f, ncont);
  for ic := 1 to ncont do
  begin
    ReadLn(f, name);
    name := Trim(name);
    ReadLn(f, eps_d, u, delta, d);
    for i := 1 to ne do Read(f, fRef[i]);
    ReadLn(f);
    ReadLn(f, ucRef);
    ReadLn(f, nrootRef);
    for k := 1 to nrootRef do
    begin
      ReadLn(f, rUp[k], rDn[k], rGp[k]);
      for i := 1 to 8 do Read(f, rB[k, i]);
      ReadLn(f);
      for i := 1 to 2 * nw do Read(f, rRho[k, i]);
      ReadLn(f);
    end;
    ntot := ntot + 1;
    caseOk := True;
    for i := 1 to ne do Cmp(Occupation(elev[i], delta, d), fRef[i], TOL_ULP * EPS * sq, 'F(E)');
    Cmp(CriticalU(delta, d), ucRef, TOL_ULP * EPS * sq * ucRef, 'U_c');
    ClearProblem(p);
    p.eps_d := eps_d; p.u := u; p.delta := delta; p.d := d;
    ScfRoots(p, x, nroot, ok);
    if (not ok) or (nroot <> nrootRef) then
    begin
      caseOk := False;
      WriteLn('  roots: got ', nroot, ' expected ', nrootRef);
    end
    else
      for k := 1 to nroot do
      begin
        kappa := Max(1.0, u / delta) / Min(1.0, rGp[k]);
        tolN := TOL_ULP * EPS * sq * kappa;
        nUp := Occupation(eps_d + u * x[k], delta, d);
        Cmp(x[k], rDn[k], tolN, 'n_dn');
        Cmp(nUp, rUp[k], tolN, 'n_up');
        levSpin[1] := eps_d + u * x[k];
        levSpin[2] := eps_d + u * nUp;
        for j := 1 to 2 do
        begin
          if d <> 0.0 then
          begin
            BoundStates(levSpin[j], delta, d, b, ok);
            if not ok then
            begin
              caseOk := False;
              WriteLn('  split-off state not resolved');
            end;
            for i := 0 to 1 do
            begin
              tolS := TOL_ULP * EPS * Max(1.0, Abs(Ln(rB[k, 4 * (j - 1) + 2 * i + 1])))
                      + rB[k, 4 * (j - 1) + 2 * i + 2] * u * tolN / rB[k, 4 * (j - 1) + 2 * i + 1];
              Cmp(b[2 * i + 1], rB[k, 4 * (j - 1) + 2 * i + 1], tolS * rB[k, 4 * (j - 1) + 2 * i + 1], 's');
              Cmp(b[2 * i + 2], rB[k, 4 * (j - 1) + 2 * i + 2],
                  (2.0 * tolS + TOL_ULP * EPS) * rB[k, 4 * (j - 1) + 2 * i + 2], 'Z');
            end;
          end;
          if d <> 0.0 then scale := d else scale := 1.0;
          tolRho := (8.0 * TOL_ULP * EPS + u * tolN / delta) / (PI_ * delta);
          for i := 1 to nw do
            Cmp(SpectralDensity(wfac[i] * scale, levSpin[j], delta, d), rRho[k, (j - 1) * nw + i], tolRho, 'rho');
        end;
      end;
    Report;
  end;

  { -- discrete baths ------------------------------------------------------------------ }
  ReadLn(f, ndisc);
  for ic := 1 to ndisc do
  begin
    ReadLn(f, name);
    name := Trim(name);
    ClearProblem(p);
    p.discrete := True;
    ReadLn(f, p.nsite, p.n_up, p.n_dn, p.u);
    for i := 1 to p.nsite do
    begin
      for j := 1 to p.nsite do Read(f, p.h[i, j]);
      ReadLn(f);
    end;
    for i := 1 to p.nsite do Read(f, p.eps[i]);
    ReadLn(f);
    p.eps_d := p.eps[1];
    ReadLn(f, eExRef, ndimRef);
    ReadLn(f, nrootRef);
    for k := 1 to nrootRef do ReadLn(f, rUp[k], rDn[k], rE[k], rGp[k], rFgap[k]);
    ntot := ntot + 1;
    caseOk := True;
    hn := Max(1.0, p.u);
    for i := 1 to p.nsite do
    begin
      rowsum := Abs(p.eps[i]);
      for j := 1 to p.nsite do rowsum := rowsum + Abs(p.h[i, j]);
      hn := Max(hn, rowsum);
    end;
    { exact ground state of the sector with the L0 machinery }
    ClearModel(m);
    m.nsite := p.nsite;
    for i := 1 to p.nsite do
    begin
      for j := 1 to p.nsite do m.h[i, j] := p.h[i, j];
      m.eps[i] := p.eps[i];
    end;
    m.u[1] := p.u;
    Diagonalise(m, p.n_up + p.n_dn, p.n_up - p.n_dn, sec);
    if sec.ndim <> ndimRef then
    begin
      caseOk := False;
      WriteLn('  sector dimension differs');
    end
    else
      Cmp(sec.energies[1], eExRef, TOL_ULP * EPS * Sqrt(ndimRef) * Max(Max(1.0, Abs(eExRef)), p.u * p.nsite), 'E_exact');
    ScfRoots(p, x, nroot, ok);
    if (not ok) or (nroot <> nrootRef) then
    begin
      caseOk := False;
      WriteLn('  roots: got ', nroot, ' expected ', nrootRef);
    end
    else
      for k := 1 to nroot do
      begin
        tolN := TOL_ULP * EPS * Sqrt(p.nsite) * hn / Min(1.0, rFgap[k]) * Max(1.0, p.u) / Min(1.0, rGp[k]);
        nUp := Occ(p, p.eps_d + p.u * x[k], 0);
        Cmp(x[k], rDn[k], tolN, 'n_dn');
        Cmp(nUp, rUp[k], tolN, 'n_up');
        eHf := HFEnergy(p, x[k]);
        tolE := TOL_ULP * EPS * Sqrt(p.nsite) * hn * Max(1.0, p.u);
        Cmp(eHf, rE[k], tolE, 'E_HF');
        if (sec.ndim > 0) and (eHf < sec.energies[1] - tolE) then
        begin
          caseOk := False;
          WriteLn('  E_HF below the exact energy');
        end;
      end;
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
