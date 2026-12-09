{ hf_two_imp.pas -- heavy-fermions Pascal backend, level L5 (first increment): two Kondo spins on an open
  tight-binding chain (exact diagonalisation by sectors of total Sz), the RKKY coupling of the chain at second
  order in J_K, and Doniach's crossing of the Kondo and RKKY scales by Lambert's W.

  Line for line with shared/physics/hf_two_imp.py and backends/fortran/src/hf_two_imp.f90 (canonical tier
  shared/canonical-equations/hf-l5-two-impurities.md, HF-L5-1 .. HF-L5-4). Conventions as the oracle: chain mode
  2 i + s (site i = 0 .. L-1, spin s = 0 up, 1 down), Jordan-Wigner sign (-1)^(occupied modes below); the two
  impurity spins are the bits 0 and 1 of a separate index (bit set = spin up) and carry no fermion sign. Sector
  basis: impurity index 0 .. 3 outer, chain states of the matching chain 2Sz in increasing bit-mask order inner.
  Eigenvalues by hf_ed's Jacobi rotations (ascending). Constants that FPC would fold in single precision are
  written as Double(...).

  License: Apache-2.0. ASCII-only source. }

unit hf_two_imp;

{$mode objfpc}{$H+}

interface

uses
  hf_ed;

const
  TI_DEGEN = 1.0e-9;      { levels closer than this are one multiplet }

procedure TiSectorBasis(nchain, nel, twosz: LongInt; out st, im: TIntVec; out ndim: LongInt);
procedure TiHamiltonian(nchain: LongInt; t, jk: Double; r1, r2: LongInt; const st, im: TIntVec;
                        ndim: LongInt; out h: TMat);
function TiSpinCorrelation(const vec: TVec; const st, im: TIntVec; ndim, nchain: LongInt): Double;
procedure TiTwoImpurity(nchain: LongInt; t, jk: Double; r1, r2: LongInt;
                        out e0: Double; out spin: LongInt; out s1s2, eSinglet, eTriplet: Double);
function TiRkkyChain(nchain: LongInt; t, jk: Double; r1, r2: LongInt): Double;
function TiLambertW(z: Double; branch: LongInt): Double;
function TiDoniachCrossing(c: Double; branch: LongInt): Double;

implementation

function JwSign(state, m: LongInt): Double;
var
  k, cnt: LongInt;
begin
  cnt := 0;
  for k := 0 to m - 1 do
    if (state shr k) and 1 = 1 then Inc(cnt);
  if Odd(cnt) then JwSign := -1.0 else JwSign := 1.0;
end;

function Bit(state, m: LongInt): Boolean;
begin
  Bit := (state shr m) and 1 = 1;
end;

{ c+(mto) c(mfrom) |state>; ok = False if it vanishes }
procedure Flip(state, mfrom, mto: LongInt; out outs: LongInt; out sg: Double; out ok: Boolean);
var
  s1: LongInt;
begin
  ok := False;
  outs := 0;
  sg := 0.0;
  if not Bit(state, mfrom) then Exit;
  sg := JwSign(state, mfrom);
  s1 := state and not (1 shl mfrom);
  if Bit(s1, mto) then Exit;
  sg := sg * JwSign(s1, mto);
  outs := s1 or (1 shl mto);
  ok := True;
end;

procedure TiSectorBasis(nchain, nel, twosz: LongInt; out st, im: TIntVec; out ndim: LongInt);
var
  imp, tsi, nd, k, pass: LongInt;
  cs: TIntVec;
begin
  st := nil;
  im := nil;
  cs := nil;
  ndim := 0;
  for pass := 1 to 2 do
  begin
    ndim := 0;
    for imp := 0 to 3 do
    begin
      tsi := 0;
      if Bit(imp, 0) then Inc(tsi) else Dec(tsi);
      if Bit(imp, 1) then Inc(tsi) else Dec(tsi);
      SectorStates(nchain, nel, twosz - tsi, cs, nd);
      if pass = 2 then
        for k := 1 to nd do
        begin
          st[ndim + k] := cs[k];
          im[ndim + k] := imp;
        end;
      ndim := ndim + nd;
    end;
    if pass = 1 then
    begin
      SetLength(st, ndim + 1);
      SetLength(im, ndim + 1);
    end;
  end;
end;

procedure TiHamiltonian(nchain: LongInt; t, jk: Double; r1, r2: LongInt; const st, im: TIntVec;
                        ndim: LongInt; out h: TMat);
var
  index: array of array of LongInt;
  k, i, s, a, r, imp, outs, nu, nd, tgt: LongInt;
  sg, szi: Double;
  ok, up: Boolean;
  sites: array[1..2] of LongInt;
begin
  sites[1] := r1;
  sites[2] := r2;
  index := nil;
  SetLength(index, 1 shl (2 * nchain), 4);
  for k := 0 to High(index) do
    for i := 0 to 3 do index[k][i] := 0;
  for k := 1 to ndim do index[st[k]][im[k]] := k;
  h := nil;
  SetLength(h, ndim + 1, ndim + 1);
  for i := 0 to ndim do
    for k := 0 to ndim do h[i][k] := 0.0;
  for k := 1 to ndim do
  begin
    imp := im[k];
    for i := 0 to nchain - 2 do
      for s := 0 to 1 do
      begin
        Flip(st[k], 2 * (i + 1) + s, 2 * i + s, outs, sg, ok);
        if ok then h[index[outs][imp]][k] := h[index[outs][imp]][k] - t * sg;
        Flip(st[k], 2 * i + s, 2 * (i + 1) + s, outs, sg, ok);
        if ok then h[index[outs][imp]][k] := h[index[outs][imp]][k] - t * sg;
      end;
    for a := 1 to 2 do
    begin
      r := sites[a];
      up := Bit(imp, a - 1);
      nu := Ord(Bit(st[k], 2 * r));
      nd := Ord(Bit(st[k], 2 * r + 1));
      if up then szi := 0.5 else szi := -0.5;
      h[k][k] := h[k][k] + jk * szi * 0.5 * (nu - nd);
      if not up then
      begin
        Flip(st[k], 2 * r, 2 * r + 1, outs, sg, ok);            { s- with S+ }
        if ok then
        begin
          tgt := index[outs][imp or (1 shl (a - 1))];
          h[tgt][k] := h[tgt][k] + 0.5 * jk * sg;
        end;
      end
      else
      begin
        Flip(st[k], 2 * r + 1, 2 * r, outs, sg, ok);            { s+ with S- }
        if ok then
        begin
          tgt := index[outs][imp and not (1 shl (a - 1))];
          h[tgt][k] := h[tgt][k] + 0.5 * jk * sg;
        end;
      end;
    end;
  end;
end;

function TiSpinCorrelation(const vec: TVec; const st, im: TIntVec; ndim, nchain: LongInt): Double;
var
  index: array of array of LongInt;
  k, i, sw: LongInt;
  s1, s2, val: Double;
begin
  index := nil;
  SetLength(index, 1 shl (2 * nchain), 4);
  for k := 0 to High(index) do
    for i := 0 to 3 do index[k][i] := 0;
  for k := 1 to ndim do index[st[k]][im[k]] := k;
  val := 0.0;
  for k := 1 to ndim do
  begin
    if vec[k] = 0.0 then continue;
    if Bit(im[k], 0) then s1 := 0.5 else s1 := -0.5;
    if Bit(im[k], 1) then s2 := 0.5 else s2 := -0.5;
    val := val + vec[k] * vec[k] * s1 * s2;
    if Bit(im[k], 0) <> Bit(im[k], 1) then
    begin
      sw := 3 - im[k];
      val := val + 0.5 * vec[k] * vec[index[st[k]][sw]];
    end;
  end;
  TiSpinCorrelation := val;
end;

procedure DiagSector(nchain: LongInt; t, jk: Double; r1, r2, tw: LongInt;
                     out st, im: TIntVec; out ndim: LongInt; out lev: TVec; out vec: TMat);
var
  h: TMat;
  nsweep: LongInt;
begin
  TiSectorBasis(nchain, nchain, tw, st, im, ndim);
  TiHamiltonian(nchain, t, jk, r1, r2, st, im, ndim, h);
  JacobiEigen(h, ndim, lev, vec, nsweep);
end;

function LowestNotIn(const a: TVec; na: LongInt; const b: TVec; nb: LongInt): Double;
var
  i, j: LongInt;
  dmin: Double;
begin
  LowestNotIn := 1.0e308;
  for i := 1 to na do
  begin
    dmin := 1.0e308;
    for j := 1 to nb do
      if Abs(b[j] - a[i]) < dmin then dmin := Abs(b[j] - a[i]);
    if dmin < TI_DEGEN then continue;
    LowestNotIn := a[i];
    Exit;
  end;
end;

procedure TiTwoImpurity(nchain: LongInt; t, jk: Double; r1, r2: LongInt;
                        out e0: Double; out spin: LongInt; out s1s2, eSinglet, eTriplet: Double);
var
  st0, im0, st2, im2, st4, im4: TIntVec;
  lev0, lev2, lev4, gs: TVec;
  v0, v2, v4: TMat;
  n0, n2, n4, k, i, nmatch: LongInt;
  eq: Double;
begin
  DiagSector(nchain, t, jk, r1, r2, 0, st0, im0, n0, lev0, v0);
  DiagSector(nchain, t, jk, r1, r2, 2, st2, im2, n2, lev2, v2);
  DiagSector(nchain, t, jk, r1, r2, 4, st4, im4, n4, lev4, v4);
  eSinglet := LowestNotIn(lev0, n0, lev2, n2);
  eTriplet := LowestNotIn(lev2, n2, lev4, n4);
  eq := lev4[1];
  spin := 0;
  e0 := eSinglet;
  if eTriplet < e0 then
  begin
    spin := 1;
    e0 := eTriplet;
  end;
  if eq < e0 then
  begin
    spin := 2;
    e0 := eq;
  end;
  nmatch := 0;
  k := 0;
  for i := 1 to n0 do
    if Abs(lev0[i] - e0) < TI_DEGEN then
    begin
      Inc(nmatch);
      if k = 0 then k := i;
    end;
  if nmatch <> 1 then
  begin
    WriteLn('TiTwoImpurity: ground multiplet appears more than once in 2Sz = 0');
    Halt(2);
  end;
  gs := nil;
  SetLength(gs, n0 + 1);
  for i := 1 to n0 do gs[i] := v0[i][k];
  s1s2 := TiSpinCorrelation(gs, st0, im0, n0, nchain);
end;

function TiRkkyChain(nchain: LongInt; t, jk: Double; r1, r2: LongInt): Double;
var
  a: TMat;
  e: TVec;
  phi: TMat;
  i, n, m, nocc, ia, ib, nsweep: LongInt;
  j: Double;
begin
  a := nil;
  SetLength(a, nchain + 1, nchain + 1);
  for i := 0 to nchain do
    for n := 0 to nchain do a[i][n] := 0.0;
  for i := 1 to nchain - 1 do
  begin
    a[i][i + 1] := -t;
    a[i + 1][i] := -t;
  end;
  JacobiEigen(a, nchain, e, phi, nsweep);
  nocc := nchain div 2;
  ia := r1 + 1;
  ib := r2 + 1;
  j := 0.0;
  for n := 1 to nocc do
    for m := nocc + 1 to nchain do
      j := j - phi[ia][n] * phi[ia][m] * phi[ib][n] * phi[ib][m] / (e[m] - e[n]);
  TiRkkyChain := jk * jk * j;
end;

function TiLambertW(z: Double; branch: LongInt): Double;
var
  p, ew, f, w, wn, l1, eps: Double;
  it: LongInt;
begin
  if (z < -Exp(Double(-1.0))) or (z >= 0.0) then
  begin
    WriteLn('TiLambertW: z outside [-1/e, 0)');
    Halt(2);
  end;
  eps := Double(2.220446049250313e-16);
  p := 2.0 * (1.0 + Exp(Double(1.0)) * z);
  if p < 0.0 then p := 0.0;
  p := Sqrt(p);
  if branch = -1 then
  begin
    if p < 0.5 then w := -1.0 - p - p * p / 3.0
    else
    begin
      l1 := Ln(-z);
      w := l1 - Ln(-l1);
    end;
  end
  else
  begin
    if p < 0.5 then w := -1.0 + p - p * p / 3.0
    else w := z;
  end;
  for it := 1 to 100 do
  begin
    ew := Exp(w);
    f := w * ew - z;
    if f = 0.0 then break;
    wn := w - f / (ew * (w + 1.0) - (w + 2.0) * f / (2.0 * w + 2.0));
    if Abs(wn - w) <= 4.0 * eps * Abs(wn) then
    begin
      w := wn;
      break;
    end;
    w := wn;
  end;
  TiLambertW := w;
end;

function TiDoniachCrossing(c: Double; branch: LongInt): Double;
begin
  TiDoniachCrossing := -1.0 / (2.0 * TiLambertW(-Sqrt(c) / 2.0, branch));
end;

end.
