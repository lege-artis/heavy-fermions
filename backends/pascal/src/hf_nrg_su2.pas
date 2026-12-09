{ hf_nrg_su2.pas -- heavy-fermions reference, level L3: the numerical renormalisation group with the spin SU(2)
  symmetry used, for the single-impurity Anderson model, Pascal.

  The canonical numbers are those of the Python oracle shared/physics/hf_nrg_su2.py; this unit reproduces them
  with its own arithmetic, line for line with the Fortran module backends/fortran/src/hf_nrg_su2.f90. The chain,
  the eigensolver (Tred2/Tql2), the sort and Wilson's T_K are those of unit hf_nrg.

  Blocks and operators (shared/canonical-equations/hf-l3-nrg.md, HF-L3-4):
    * a block is labelled by the charge Q and the doubled total spin 2S, and holds one entry per multiplet;
    * operators are reduced matrix elements (Wigner-Eckart, Condon-Shortley phases),
      <r' S' m'| f+_sigma |r S m> = <S m; 1/2 sigma | S' m'> <r'|| f+ ||r>;
    * a multiplet of step N+1 couples a kept multiplet r with the new site in configuration 0 (empty), 1 = p or
      2 = m (the doublet coupled to S_r + 1/2 or S_r - 1/2) or 3 (the pair c+_up c+_dn |0>); the coefficients of
      the hopping and of the new site's f+ are computed from the highest-weight states, expanded in the product
      basis with Clebsch-Gordan coefficients; the new site's operators stand to the left (hf_nrg's sign);
    * truncation by energy in multiplets (at most cap, whole degenerate sets), thermodynamics from all
      multiplets of H_N weighted by 2S + 1.

  Matrices are TMat, a[i][j], 1-based; an absent reduced element has length 0.

  License: Apache-2.0. ASCII-only source. }

unit hf_nrg_su2;

{$mode objfpc}{$H+}

interface

uses
  hf_ed, hf_nrg;

const
  NKEEP_CAP_SU2 = 4000;    { multiplets }

function CgHalf(j2, m2, sig, jj2, mm2: LongInt): Double;
procedure NrgRunSU2(eps_d, u, gamma, lam: Double; nmax: LongInt; emax: Double; cap: LongInt; impurity: Boolean;
                    nlow: LongInt; out tchi: TVec; out nmult, nstates, nkept: TIntArr; out elow: TMat);
procedure ImpuritySusceptibilitySU2(eps_d, u, gamma, lam: Double; nmax: LongInt; emax: Double; cap: LongInt;
                                    nlow: LongInt; out t, tchiImp: TVec; out elow: TMat;
                                    out nmult, nstates, nkept: TIntArr; out tk: Double; out hasTk: Boolean);

implementation

const
  PAR: array[0..3] of LongInt = (1, -1, -1, 1);   { (-1)^n(s), site states 0, up, dn, updown }

type
  TSBlk = record
    n: LongInt;
    e: TVec;                       { e[1..n] }
    v: TMat;                       { v[1..n][1..n], eigenvectors in columns }
    off, len: array[0..3] of LongInt;
  end;
  TSBlkGrid = array of array of TSBlk;    { [q][s2] }
  TSMatGrid = array of array of TMat;     { [q][s2] }
  TExp = record
    nterm: LongInt;
    m2, st: array[1..2] of LongInt;
    co: array[1..2] of Double;
  end;

{ <j m; 1/2 sigma | J M>, all doubled, sigma = +-1, Condon-Shortley. }
function CgHalf(j2, m2, sig, jj2, mm2: LongInt): Double;
begin
  Result := 0.0;
  if (mm2 <> m2 + sig) or (Abs(m2) > j2) or (Abs(mm2) > jj2) then Exit;
  { Double(2.0): FPC gives an untyped real constant the smallest type that holds it, and on x86-64 an integer
    divided by a Single constant is evaluated in single precision (found by the golden test, 2026-12-01) }
  if jj2 = j2 + 1 then
    Result := Sqrt((j2 + sig * m2 + 2) / (Double(2.0) * (j2 + 1)))
  else if jj2 = j2 - 1 then
    Result := -sig * Sqrt((j2 - sig * m2) / (Double(2.0) * (j2 + 1)));
end;

{ <s'| c_sigma |s> in the site basis (0, up, dn, updown = c+_up c+_dn |0>) }
function CVal(sig, sp, s: LongInt): Double;
begin
  Result := 0.0;
  if sig = 1 then
  begin
    if (sp = 0) and (s = 1) then Result := 1.0;
    if (sp = 2) and (s = 3) then Result := 1.0;
  end
  else
  begin
    if (sp = 0) and (s = 2) then Result := 1.0;
    if (sp = 1) and (s = 3) then Result := -1.0;
  end;
end;

{ the highest-weight state |S S> of a new multiplet built from (r, 2S_r) and configuration c, in the product basis }
function Expand(s2new, s2r, c: LongInt): TExp;
var
  i, sig, s: LongInt;
  k: Double;
begin
  Result.nterm := 0;
  for i := 1 to 2 do
  begin
    Result.m2[i] := 0;
    Result.st[i] := 0;
    Result.co[i] := 0.0;
  end;
  if (c = 0) or (c = 3) then
  begin
    Result.nterm := 1;
    Result.m2[1] := s2r;
    Result.st[1] := c;
    Result.co[1] := 1.0;
    Exit;
  end;
  for i := 1 to 2 do
  begin
    if i = 1 then begin sig := 1; s := 1; end else begin sig := -1; s := 2; end;
    k := CgHalf(s2r, s2new - sig, sig, s2new, s2new);
    if k <> 0.0 then
    begin
      Inc(Result.nterm);
      Result.m2[Result.nterm] := s2new - sig;
      Result.st[Result.nterm] := s;
      Result.co[Result.nterm] := k;
    end;
  end;
end;

{ the hopping between segment (r, c) and segment (r', c') of a new block of spin S, per unit <r'||f+||r> }
function KHop(s2, s2rp, cp, s2r, c: LongInt): Double;
var
  a, b: TExp;
  i, j, sig: LongInt;
  v, cg: Double;
begin
  Result := 0.0;
  a := Expand(s2, s2rp, cp);
  b := Expand(s2, s2r, c);
  for i := 1 to a.nterm do
    for j := 1 to b.nterm do
    begin
      sig := 1;
      while sig >= -1 do
      begin
        v := CVal(sig, a.st[i], b.st[j]);
        if v <> 0.0 then
        begin
          cg := CgHalf(s2r, b.m2[j], sig, s2rp, a.m2[i]);
          if cg <> 0.0 then Result := Result + a.co[i] * b.co[j] * PAR[a.st[i]] * v * cg;
        end;
        sig := sig - 2;
      end;
    end;
end;

{ <a' S' S'| f+_new,sigma |a S S> for a, a' built on the same old multiplet (spin S_r); sigma = +1 if S' = S + 1/2 }
function KNewSite(s2p, cp, s2, c, s2r: LongInt): Double;
var
  a, b: TExp;
  i, j, sig: LongInt;
  v: Double;
begin
  if s2p = s2 + 1 then sig := 1 else sig := -1;
  Result := 0.0;
  a := Expand(s2p, s2r, cp);
  b := Expand(s2, s2r, c);
  for i := 1 to a.nterm do
    for j := 1 to b.nterm do
    begin
      if a.m2[i] <> b.m2[j] then Continue;
      v := CVal(sig, b.st[j], a.st[i]);              { <s'|c+_sig|s> = <s|c_sig|s'> }
      if v <> 0.0 then Result := Result + a.co[i] * b.co[j] * v;
    end;
end;

{ the old block feeding new block (q, s2) through configuration c }
procedure OldOf(q, s2, c: LongInt; out oq, os: LongInt);
begin
  case c of
    0: begin oq := q; os := s2; end;
    1: begin oq := q - 1; os := s2 - 1; end;
    2: begin oq := q - 1; os := s2 + 1; end;
  else
    begin oq := q - 2; os := s2; end;
  end;
end;

{ The O(n^3) kernel below is compiled without range checks, as hf_nrg's: every index is bounded by its loop and
  the block sizes set here; the golden test exercises it with -Cr on in all other code. }
{$PUSH}{$R-}

{ red[t][q][s2], t = 0: <(q+1, s2+1)|| f+ ||(q, s2)>, t = 1: <(q+1, s2-1)|| f+ ||(q, s2)>; nred the same for the new site }
procedure AddSiteSU2(qm, sm: LongInt; const old: TSBlkGrid; const red: array of TSMatGrid; hop, scale: Double;
                     var nw: TSBlkGrid; var nred: array of TSMatGrid);
var
  q, s2, c, cp, oq, os, opq, ops, dim, k, t, s2p, qt, i, j, r, o, m, op, mp: LongInt;
  kk, cg, x, acc: Double;
  h: TMat;
begin
  for q := 0 to qm do
    for s2 := 0 to sm do
    begin
      with nw[q][s2] do
      begin
        n := 0;
        for c := 0 to 3 do begin off[c] := 0; len[c] := 0; end;
        SetLength(e, 0);
        SetLength(v, 0);
      end;
      dim := 0;
      for c := 0 to 3 do
      begin
        OldOf(q, s2, c, oq, os);
        if (oq < 0) or (os < 0) or (os > sm) then Continue;
        if old[oq][os].n = 0 then Continue;
        nw[q][s2].off[c] := dim;
        nw[q][s2].len[c] := old[oq][os].n;
        dim := dim + old[oq][os].n;
      end;
      if dim = 0 then Continue;
      SetLength(h, 0);
      SetLength(h, dim + 1, dim + 1);
      for i := 1 to dim do for j := 1 to dim do h[i][j] := 0.0;
      for c := 0 to 3 do
      begin
        OldOf(q, s2, c, oq, os);
        for k := 1 to nw[q][s2].len[c] do
          h[nw[q][s2].off[c] + k][nw[q][s2].off[c] + k] := scale * old[oq][os].e[k];
      end;
      for cp := 0 to 3 do
      begin
        if nw[q][s2].len[cp] = 0 then Continue;
        OldOf(q, s2, cp, opq, ops);
        for c := 0 to 3 do
        begin
          if nw[q][s2].len[c] = 0 then Continue;
          OldOf(q, s2, c, oq, os);
          if opq <> oq + 1 then Continue;
          if ops = os + 1 then t := 0
          else if ops = os - 1 then t := 1
          else Continue;
          if Length(red[t][oq][os]) = 0 then Continue;
          kk := KHop(s2, ops, cp, os, c);
          if kk = 0.0 then Continue;
          o := nw[q][s2].off[c];
          m := nw[q][s2].len[c];
          op := nw[q][s2].off[cp];
          mp := nw[q][s2].len[cp];
          for i := 1 to mp do
            for j := 1 to m do
            begin
              x := hop * kk * red[t][oq][os][i][j];
              h[op + i][o + j] := h[op + i][o + j] + x;
              h[o + j][op + i] := h[o + j][op + i] + x;
            end;
        end;
      end;
      SetLength(nw[q][s2].e, dim + 1);
      SymEigen(dim, h, nw[q][s2].e);
      nw[q][s2].v := h;
      h := nil;
      nw[q][s2].n := dim;
    end;
  { the reduced elements of the new site's f+ in the new eigenbasis }
  for q := 0 to qm do
    for s2 := 0 to sm do
      for t := 0 to 1 do
      begin
        SetLength(nred[t][q][s2], 0);
        if nw[q][s2].n = 0 then Continue;
        if t = 0 then s2p := s2 + 1 else s2p := s2 - 1;
        qt := q + 1;
        if (s2p < 0) or (s2p > sm) or (qt > qm) then Continue;
        if nw[qt][s2p].n = 0 then Continue;
        SetLength(nred[t][q][s2], nw[qt][s2p].n + 1, nw[q][s2].n + 1);
        for i := 1 to nw[qt][s2p].n do for j := 1 to nw[q][s2].n do nred[t][q][s2][i][j] := 0.0;
        for cp := 0 to 3 do
        begin
          if nw[qt][s2p].len[cp] = 0 then Continue;
          OldOf(qt, s2p, cp, opq, ops);
          for c := 0 to 3 do
          begin
            if nw[q][s2].len[c] = 0 then Continue;
            OldOf(q, s2, c, oq, os);
            if (opq <> oq) or (ops <> os) then Continue;
            kk := KNewSite(s2p, cp, s2, c, os);
            if kk = 0.0 then Continue;
            o := nw[q][s2].off[c];
            m := nw[q][s2].len[c];
            op := nw[qt][s2p].off[cp];
            mp := nw[qt][s2p].len[cp];
            for i := 1 to nw[qt][s2p].n do
              for j := 1 to nw[q][s2].n do
              begin
                acc := 0.0;
                for r := 1 to mp do acc := acc + nw[qt][s2p].v[op + r][i] * nw[q][s2].v[o + r][j];
                nred[t][q][s2][i][j] := nred[t][q][s2][i][j] + kk * acc;
              end;
          end;
        end;
        if t = 0 then cg := CgHalf(s2, s2, 1, s2p, s2p) else cg := CgHalf(s2, s2, -1, s2p, s2p);
        for i := 1 to nw[qt][s2p].n do for j := 1 to nw[q][s2].n do nred[t][q][s2][i][j] := nred[t][q][s2][i][j] / cg;
      end;
end;

{$POP}

procedure NrgRunSU2(eps_d, u, gamma, lam: Double; nmax: LongInt; emax: Double; cap: LongInt; impurity: Boolean;
                    nlow: LongInt; out tchi: TVec; out nmult, nstates, nkept: TIntArr; out elow: TMat);
var
  qm, sm, q, s2, n, first, ntot, k, i, nk, t, qt, s2p, a, b: LongInt;
  old, nw: TSBlkGrid;
  red, nred: array[0..1] of TSMatGrid;
  alle, es: TVec;
  alls: TIntArr;
  hop, shift, ecut, w, zsum, s1, ss: Double;
  e0: array[1..3] of Double;
begin
  qm := 2 * (nmax + 3);
  sm := nmax + 4;
  SetLength(old, qm + 1, sm + 1);
  SetLength(nw, qm + 1, sm + 1);
  for t := 0 to 1 do
  begin
    SetLength(red[t], qm + 1, sm + 1);
    SetLength(nred[t], qm + 1, sm + 1);
  end;
  for q := 0 to qm do
    for s2 := 0 to sm do
    begin
      old[q][s2].n := 0;
      nw[q][s2].n := 0;
    end;
  SetLength(tchi, nmax + 1);
  SetLength(nmult, nmax + 1);
  SetLength(nstates, nmax + 1);
  SetLength(nkept, nmax + 1);
  SetLength(elow, nlow + 1, nmax + 1);
  for i := 1 to nlow do for n := 0 to nmax do elow[i][n] := 0.0;
  if impurity then
  begin
    e0[1] := 0.0 / lam;
    e0[2] := eps_d / lam;
    e0[3] := (2.0 * eps_d + u) / lam;
  end
  else
    for i := 1 to 3 do e0[i] := 0.0;
  old[0][0].n := 1;  SetLength(old[0][0].e, 2);  old[0][0].e[1] := e0[1];
  old[1][1].n := 1;  SetLength(old[1][1].e, 2);  old[1][1].e[1] := e0[2];
  old[2][0].n := 1;  SetLength(old[2][0].e, 2);  old[2][0].e[1] := e0[3];
  SetLength(red[0][0][0], 2, 2);  red[0][0][0][1][1] := 1.0;            { <1/2|| d+ ||0> = 1 }
  SetLength(red[1][1][1], 2, 2);  red[1][1][1][1][1] := -Sqrt(Double(2.0));   { <2|| d+ ||1/2> = -sqrt(2); Double: FPC folds Sqrt(2.0) in single precision }
  first := 0;
  if not impurity then
  begin
    tchi[0] := 0.125;
    nmult[0] := 3;
    nstates[0] := 4;
    nkept[0] := 3;
    first := 1;
  end;
  for n := first to nmax do
  begin
    if impurity and (n = 0) then hop := ImpurityCoupling(gamma)
    else hop := WilsonHopping(n - 1, lam);
    AddSiteSU2(qm, sm, old, red, Exp(((n - 1) / 2.0) * Ln(lam)) * hop, Sqrt(lam), nw, nred);
    ntot := 0;
    for q := 0 to qm do for s2 := 0 to sm do ntot := ntot + nw[q][s2].n;
    SetLength(alle, ntot + 1);
    SetLength(alls, ntot + 1);
    i := 0;
    for q := 0 to qm do
      for s2 := 0 to sm do
        for k := 1 to nw[q][s2].n do
        begin
          Inc(i);
          alle[i] := nw[q][s2].e[k];
          alls[i] := s2;
        end;
    shift := alle[1];
    for i := 2 to ntot do if alle[i] < shift then shift := alle[i];
    zsum := 0.0;
    s1 := 0.0;
    nstates[n] := 0;
    for i := 1 to ntot do
    begin
      w := Exp(-BETA_BAR * (alle[i] - shift)) * (alls[i] + 1);
      ss := alls[i] / Double(2.0);
      zsum := zsum + w;
      s1 := s1 + w * ss * (ss + 1.0) / 3.0;
      nstates[n] := nstates[n] + alls[i] + 1;
    end;
    tchi[n] := s1 / zsum;
    SetLength(es, ntot + 1);
    for i := 1 to ntot do es[i] := alle[i] - shift;
    HeapSort(ntot, es);
    k := 0;
    for i := 1 to ntot do if es[i] <= emax then Inc(k);
    if (cap > 0) and (k > cap) then k := cap;
    if k < 1 then k := 1;
    while (k < ntot) and (es[k + 1] - es[k] < DEGEN_TOL) do Inc(k);
    ecut := es[k];
    nmult[n] := ntot;
    nkept[n] := k;
    for i := 1 to nlow do if i <= ntot then elow[i][n] := es[i];
    for q := 0 to qm do
      for s2 := 0 to sm do
      begin
        old[q][s2].n := 0;
        SetLength(old[q][s2].e, 0);
        if nw[q][s2].n = 0 then Continue;
        nk := 0;
        { margin of half the gap the cut lies in (x87, as hf_nrg) }
        for i := 1 to nw[q][s2].n do if nw[q][s2].e[i] - shift <= ecut + 0.5 * DEGEN_TOL then Inc(nk);
        old[q][s2].n := nk;
        if nk > 0 then
        begin
          SetLength(old[q][s2].e, nk + 1);
          for i := 1 to nk do old[q][s2].e[i] := nw[q][s2].e[i] - shift;
        end;
      end;
    for t := 0 to 1 do
      for q := 0 to qm do
        for s2 := 0 to sm do
        begin
          SetLength(red[t][q][s2], 0);
          if Length(nred[t][q][s2]) = 0 then Continue;
          if t = 0 then s2p := s2 + 1 else s2p := s2 - 1;
          qt := q + 1;
          if (old[q][s2].n = 0) or (old[qt][s2p].n = 0) then Continue;
          SetLength(red[t][q][s2], old[qt][s2p].n + 1, old[q][s2].n + 1);
          for a := 1 to old[qt][s2p].n do
            for b := 1 to old[q][s2].n do red[t][q][s2][a][b] := nred[t][q][s2][a][b];
        end;
  end;
end;

procedure ImpuritySusceptibilitySU2(eps_d, u, gamma, lam: Double; nmax: LongInt; emax: Double; cap: LongInt;
                                    nlow: LongInt; out t, tchiImp: TVec; out elow: TMat;
                                    out nmult, nstates, nkept: TIntArr; out tk: Double; out hasTk: Boolean);
var
  tf: TVec;
  ef: TMat;
  nmf, nsf, nkf: TIntArr;
  n: LongInt;
begin
  NrgRunSU2(eps_d, u, gamma, lam, nmax, emax, cap, True, nlow, tchiImp, nmult, nstates, nkept, elow);
  NrgRunSU2(0.0, 0.0, 0.0, lam, nmax, emax, cap, False, nlow, tf, nmf, nsf, nkf, ef);
  SetLength(t, nmax + 1);
  for n := 0 to nmax do
  begin
    t[n] := Exp(-((n - 1) / 2.0) * Ln(lam)) / BETA_BAR;
    tchiImp[n] := tchiImp[n] - tf[n];
  end;
  KondoTemperatureWilson(nmax, t, tchiImp, tk, hasTk);
end;

end.
