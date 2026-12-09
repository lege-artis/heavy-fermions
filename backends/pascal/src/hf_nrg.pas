{ hf_nrg.pas -- heavy-fermions reference, level L3: Wilson's numerical renormalisation group for the
  single-impurity Anderson model, Pascal.

  The canonical numbers are those of the Python oracle shared/physics/hf_nrg.py; this unit reproduces them
  with its own arithmetic, line for line with the Fortran module backends/fortran/src/hf_nrg.f90.

  Model and chain (shared/canonical-equations/hf-l3-nrg.md, HF-L3-1 .. 3):
    H = eps_d n_d + U n_du n_dd + flat band of half-width 1, Gamma = pi rho0 V^2;
    t_n = (1 + 1/L)(1 - L^-(n+1)) / (2 sqrt(1 - L^-(2n+1)) sqrt(1 - L^-(2n+3))) L^(-n/2),  V0 = sqrt(2 Gamma/pi);
    H_N+1 = sqrt(L) H_N + L^(N/2) t_N sum_s (f+_Ns f_N+1,s + h.c.).

  Iteration (HF-L3-4, 5), the oracle's: blocks of fixed Q and 2Sz; |r, s> = S+_s |r>, the new site's operators
  to the left, <r', s'| f+_N f_N+1 |r, s> = (-1)^n(s') <s'|c|s> <r'|f+_N|r>; the states with E - E_0 <= emax
  are kept (at most cap; the cut moved up to the next gap larger than DEGEN_TOL); thermodynamics at
  T_N = L^(-(N-1)/2)/BETA_BAR from every eigenstate of H_N before truncation, the free chain subtracted
  (HF-L3-6); Wilson's T_K on the even-odd averaged curve (HF-L3-7).

  Routines implementing a textbook method (doctrine C3):
    Tred2     Householder reduction to tridiagonal form, transformations accumulated. Wilkinson and Reinsch,
              Handbook for Automatic Computation II (1971), contribution II/2; EISPACK (1976). O(n^3).
    Tql2      QL with implicit Wilkinson shifts, eigenvectors accumulated. Handbook II/4; EISPACK. O(n^3).
    HeapSort  ascending sort (Williams 1964; Knuth, TAOCP vol. 3, s. 5.2.3).

  Matrices are TMat = array of array of Double, a[i][j], 1-based (row and column 0 unused); an absent block
  operator has length 0.

  License: Apache-2.0. ASCII-only source. }

unit hf_nrg;

{$mode objfpc}{$H+}

interface

uses
  hf_ed;

const
  DEGEN_TOL = 1.0e-8;
  BETA_BAR = 0.6;
  TK_LEVEL = 0.0701;
  X_WINDOW = Double(2.0);   { dynamics: step N contributes its poles with E in [x0, x0 L) }
  B_BROAD = Double(0.6);    { width of the logarithmic Gaussian }

type
  TIntArr = array of LongInt;

function WilsonHopping(n: LongInt; lam: Double): Double;
function ImpurityCoupling(gamma: Double): Double;
function ALambda(lam: Double): Double;
procedure SymEigen(n: LongInt; var a: TMat; var w: TVec);
procedure HeapSort(n: LongInt; var x: TVec);
procedure NrgRun(eps_d, u, gamma, lam: Double; nmax: LongInt; emax: Double; cap: LongInt; impurity: Boolean;
                 nlow: LongInt; out tchi: TVec; out nstates, nkept: TIntArr; out elow: TMat);
procedure ImpuritySusceptibility(eps_d, u, gamma, lam: Double; nmax: LongInt; emax: Double; cap: LongInt;
                                 nlow: LongInt; out t, tchiImp: TVec; out elow: TMat; out nstates, nkept: TIntArr);
procedure KondoTemperatureWilson(nmax: LongInt; const t, tc: TVec; out tk: Double; out ok: Boolean);
{ Dynamics (HF-L3-8, 9): per step the ground multiplet's size, <n_d>, wsum[1..4][n] (weight and first moment of
  its particle and hole poles with E in [X_WINDOW, X_WINDOW L)); om[1..np], wt[1..np] the patched poles. }
procedure NrgSpectral(eps_d, u, gamma, lam: Double; nmax: LongInt; emax: Double; cap: LongInt;
                      out ground: TIntArr; out nd: TVec; out wsum: TMat; out om, wt: TVec; out np: LongInt);
function Broaden(omega: Double; np: LongInt; const om, wt: TVec; b: Double): Double;
function ASmoothed(np: LongInt; const om, wt: TVec; w0, lam, b: Double): Double;

implementation

const
  PI_ = 3.141592653589793238462643383279502884;
  SQ: array[0..3] of LongInt = (0, 1, 1, 2);
  SZ: array[0..3] of LongInt = (0, 1, -1, 0);
  PAR: array[0..3] of LongInt = (1, -1, -1, 1);
  { non-zero elements (s', s, value) of c_up and c_dn, basis (0, up, dn, updown = c+_up c+_dn |0>) }
  CUP: array[1..2, 1..3] of LongInt = ((0, 1, 1), (2, 3, 1));
  CDN: array[1..2, 1..3] of LongInt = ((0, 2, 1), (1, 3, -1));

type
  TBlk = record
    n: LongInt;
    e: TVec;            { e[1..n] }
    v: TMat;            { v[1..n][1..n], eigenvectors in columns }
    off, len: array[0..3] of LongInt;
  end;
  TBlkGrid = array of array of TBlk;       { [q][z + zm] }
  TMatGrid = array of array of TMat;       { [q][z + zm] }

function WilsonHopping(n: LongInt; lam: Double): Double;
begin
  Result := (1.0 + 1.0 / lam) * (1.0 - Exp((-n - 1) * Ln(lam)))
            / (2.0 * Sqrt(1.0 - Exp((-2 * n - 1) * Ln(lam))) * Sqrt(1.0 - Exp((-2 * n - 3) * Ln(lam))))
            * Exp(-(n / 2.0) * Ln(lam));
end;

function ImpurityCoupling(gamma: Double): Double;
begin
  Result := Sqrt(2.0 * gamma / PI_);
end;

function ALambda(lam: Double): Double;
begin
  Result := 0.5 * Ln(lam) * (1.0 + 1.0 / lam) / (1.0 - 1.0 / lam);
end;

function Hypot2(x, y: Double): Double;
var
  ax, ay, r: Double;
begin
  ax := Abs(x);
  ay := Abs(y);
  if ax < ay then begin r := ax; ax := ay; ay := r; end;
  if ax = 0.0 then Result := 0.0
  else begin r := ay / ax; Result := ax * Sqrt(1.0 + r * r); end;
end;

function SignOf(a, b: Double): Double;
begin
  if b >= 0.0 then Result := Abs(a) else Result := -Abs(a);
end;

{ The O(n^3) kernels below (Tred2, Tql2, SymEigen, AddSite) are compiled without range checks: every index is
  bounded by its loop and the block sizes set in AddSite, and the golden test exercises them with -Cr on in all
  other code. With range checks they take 5 times as long (measured 2026-11-28). }
{$PUSH}{$R-}

{ Householder: a -> Q (accumulated), d diagonal, e[2..n] subdiagonal (e[1] = 0). }
procedure Tred2(n: LongInt; var a: TMat; var d, e: TVec);
var
  i, j, k, l: LongInt;
  f, g, h, hh, scale: Double;
begin
  for i := n downto 2 do
  begin
    l := i - 1;
    h := 0.0;
    if l > 1 then
    begin
      scale := 0.0;
      for k := 1 to l do scale := scale + Abs(a[i][k]);
      if scale = 0.0 then
        e[i] := a[i][l]
      else
      begin
        for k := 1 to l do
        begin
          a[i][k] := a[i][k] / scale;
          h := h + a[i][k] * a[i][k];
        end;
        f := a[i][l];
        g := -SignOf(Sqrt(h), f);
        e[i] := scale * g;
        h := h - f * g;
        a[i][l] := f - g;
        f := 0.0;
        for j := 1 to l do
        begin
          a[j][i] := a[i][j] / h;
          g := 0.0;
          for k := 1 to j do g := g + a[j][k] * a[i][k];
          for k := j + 1 to l do g := g + a[k][j] * a[i][k];
          e[j] := g / h;
          f := f + e[j] * a[i][j];
        end;
        hh := f / (h + h);
        for j := 1 to l do
        begin
          f := a[i][j];
          g := e[j] - hh * f;
          e[j] := g;
          for k := 1 to j do a[j][k] := a[j][k] - (f * e[k] + g * a[i][k]);
        end;
      end;
    end
    else
      e[i] := a[i][l];
    d[i] := h;
  end;
  d[1] := 0.0;
  e[1] := 0.0;
  for i := 1 to n do
  begin
    l := i - 1;
    if d[i] <> 0.0 then
      for j := 1 to l do
      begin
        g := 0.0;
        for k := 1 to l do g := g + a[i][k] * a[k][j];
        for k := 1 to l do a[k][j] := a[k][j] - g * a[k][i];
      end;
    d[i] := a[i][i];
    a[i][i] := 1.0;
    for j := 1 to l do
    begin
      a[j][i] := 0.0;
      a[i][j] := 0.0;
    end;
  end;
end;

{ QL with implicit shifts on (d, e[2..n]); z holds Q on entry, the eigenvectors (columns) on exit. }
procedure Tql2(n: LongInt; var d, e: TVec; var z: TMat);
var
  i, k, l, m, iter: LongInt;
  b, c, dd, f, g, p, r, s, zi: Double;
  underflow: Boolean;
begin
  for i := 2 to n do e[i - 1] := e[i];
  e[n] := 0.0;
  for l := 1 to n do
  begin
    iter := 0;
    while True do
    begin
      m := n;
      for k := l to n - 1 do
      begin
        dd := Abs(d[k]) + Abs(d[k + 1]);
        if Abs(e[k]) <= 2.220446049250313e-16 * dd then
        begin
          m := k;
          Break;
        end;
      end;
      if m = l then Break;
      Inc(iter);
      if iter > 60 then
      begin
        WriteLn('tql2: no convergence');
        Halt(1);
      end;
      g := (d[l + 1] - d[l]) / (2.0 * e[l]);
      r := Hypot2(g, 1.0);
      g := d[m] - d[l] + e[l] / (g + SignOf(r, g));
      s := 1.0;
      c := 1.0;
      p := 0.0;
      underflow := False;
      for i := m - 1 downto l do
      begin
        f := s * e[i];
        b := c * e[i];
        r := Hypot2(f, g);
        e[i + 1] := r;
        if r = 0.0 then
        begin
          d[i + 1] := d[i + 1] - p;
          e[m] := 0.0;
          underflow := True;
          Break;
        end;
        s := f / r;
        c := g / r;
        g := d[i + 1] - p;
        r := (d[i] - g) * s + 2.0 * c * b;
        p := s * r;
        d[i + 1] := g + p;
        g := c * r - b;
        for k := 1 to n do
        begin
          zi := z[k][i + 1];
          z[k][i + 1] := s * z[k][i] + c * zi;
          z[k][i] := c * z[k][i] - s * zi;
        end;
      end;
      if underflow then Continue;
      d[l] := d[l] - p;
      e[l] := g;
      e[m] := 0.0;
    end;
  end;
end;

{ a[1..n][1..n] symmetric -> eigenvectors in its columns, w[1..n] ascending. }
procedure SymEigen(n: LongInt; var a: TMat; var w: TVec);
var
  e: TVec;
  i, j, k: LongInt;
  p, t: Double;
begin
  if n = 1 then
  begin
    w[1] := a[1][1];
    a[1][1] := 1.0;
    Exit;
  end;
  SetLength(e, n + 1);
  Tred2(n, a, w, e);
  Tql2(n, w, e, a);
  for i := 1 to n - 1 do
  begin
    k := i;
    p := w[i];
    for j := i + 1 to n do
      if w[j] < p then
      begin
        k := j;
        p := w[j];
      end;
    if k <> i then
    begin
      w[k] := w[i];
      w[i] := p;
      for j := 1 to n do
      begin
        t := a[j][i];
        a[j][i] := a[j][k];
        a[j][k] := t;
      end;
    end;
  end;
end;

{ ascending heapsort of x[1..n] }
procedure HeapSort(n: LongInt; var x: TVec);

  procedure Sift(top, bottom: LongInt);
  var
    root, child: LongInt;
    v: Double;
  begin
    root := top;
    v := x[root];
    while True do
    begin
      child := 2 * root;
      if child > bottom then Break;
      if child < bottom then
        if x[child + 1] > x[child] then Inc(child);
      if x[child] <= v then Break;
      x[root] := x[child];
      root := child;
    end;
    x[root] := v;
  end;

var
  i, last: LongInt;
  t: Double;
begin
  for i := n div 2 downto 1 do Sift(i, n);
  for last := n downto 2 do
  begin
    t := x[1];
    x[1] := x[last];
    x[last] := t;
    Sift(1, last - 1);
  end;
end;

{ Add one site to the kept blocks: new blocks and nf[spin][q][z] = <w'| f+_new,spin |w> from (q, z). }
procedure AddSite(qm, zm: LongInt; const old: TBlkGrid; const fd: array of TMatGrid; hop, scale: Double;
                  var nw: TBlkGrid; var nf: array of TMatGrid);
var
  q, z, s, sp, oq, oz, dim, spin, k, dz, qt, zt, i, j, o, m, op, mp, r: LongInt;
  h: TMat;
  ent: array[1..2, 1..3] of LongInt;
  x, acc: Double;
begin
  for q := 0 to qm do
    for z := -zm to zm do
    begin
      with nw[q][z + zm] do
      begin
        n := 0;
        for s := 0 to 3 do begin off[s] := 0; len[s] := 0; end;
        SetLength(e, 0);
        SetLength(v, 0);
      end;
      dim := 0;
      for s := 0 to 3 do
      begin
        oq := q - SQ[s];
        oz := z - SZ[s];
        if (oq < 0) or (oq > qm) or (Abs(oz) > zm) then Continue;
        if old[oq][oz + zm].n = 0 then Continue;
        nw[q][z + zm].off[s] := dim;
        nw[q][z + zm].len[s] := old[oq][oz + zm].n;
        dim := dim + old[oq][oz + zm].n;
      end;
      if dim = 0 then Continue;
      SetLength(h, 0);
      SetLength(h, dim + 1, dim + 1);
      for i := 1 to dim do for j := 1 to dim do h[i][j] := 0.0;
      for s := 0 to 3 do
        for k := 1 to nw[q][z + zm].len[s] do
          h[nw[q][z + zm].off[s] + k][nw[q][z + zm].off[s] + k] := scale * old[q - SQ[s]][z - SZ[s] + zm].e[k];
      for spin := 1 to 2 do
      begin
        if spin = 1 then ent := CUP else ent := CDN;
        for k := 1 to 2 do
        begin
          sp := ent[k, 1];
          s := ent[k, 2];
          if (nw[q][z + zm].len[s] = 0) or (nw[q][z + zm].len[sp] = 0) then Continue;
          oq := q - SQ[s];
          oz := z - SZ[s];
          if Length(fd[spin - 1][oq][oz + zm]) = 0 then Continue;
          o := nw[q][z + zm].off[s];
          m := nw[q][z + zm].len[s];
          op := nw[q][z + zm].off[sp];
          mp := nw[q][z + zm].len[sp];
          for i := 1 to mp do
            for j := 1 to m do
            begin
              x := hop * (PAR[sp] * ent[k, 3]) * fd[spin - 1][oq][oz + zm][i][j];
              h[op + i][o + j] := h[op + i][o + j] + x;
              h[o + j][op + i] := h[o + j][op + i] + x;
            end;
        end;
      end;
      SetLength(nw[q][z + zm].e, dim + 1);
      SymEigen(dim, h, nw[q][z + zm].e);
      nw[q][z + zm].v := h;
      h := nil;
      nw[q][z + zm].n := dim;
    end;
  { f+ of the new site in the new eigenbasis: <r', s'| f+_new |r, s> = delta_rr' <s'|c+|s> }
  for spin := 1 to 2 do
  begin
    if spin = 1 then begin ent := CUP; dz := 1; end else begin ent := CDN; dz := -1; end;
    for q := 0 to qm do
      for z := -zm to zm do
      begin
        SetLength(nf[spin - 1][q][z + zm], 0);
        qt := q + 1;
        zt := z + dz;
        if (nw[q][z + zm].n = 0) or (qt > qm) or (Abs(zt) > zm) then Continue;
        if nw[qt][zt + zm].n = 0 then Continue;
        SetLength(nf[spin - 1][q][z + zm], nw[qt][zt + zm].n + 1, nw[q][z + zm].n + 1);
        for i := 1 to nw[qt][zt + zm].n do
          for j := 1 to nw[q][z + zm].n do nf[spin - 1][q][z + zm][i][j] := 0.0;
        for k := 1 to 2 do
        begin
          s := ent[k, 1];
          sp := ent[k, 2];
          if (nw[q][z + zm].len[s] = 0) or (nw[qt][zt + zm].len[sp] = 0) then Continue;
          o := nw[q][z + zm].off[s];
          m := nw[q][z + zm].len[s];
          op := nw[qt][zt + zm].off[sp];
          mp := nw[qt][zt + zm].len[sp];
          for i := 1 to nw[qt][zt + zm].n do
            for j := 1 to nw[q][z + zm].n do
            begin
              acc := 0.0;
              for r := 1 to mp do acc := acc + nw[qt][zt + zm].v[op + r][i] * nw[q][z + zm].v[o + r][j];
              nf[spin - 1][q][z + zm][i][j] := nf[spin - 1][q][z + zm][i][j] + ent[k, 3] * acc;
            end;
        end;
      end;
  end;
end;

{ d+_up (from (q, z) to (q + 1, z + 1)) and n_d of the old sites in the new eigenbasis (HF-L3-8):
  <r', s'| d+ |r, s> = delta_ss' (-1)^n(s) <r'|d+|r>,  <r', s'| n_d |r, s> = delta_ss' <r'|n_d|r>. }
procedure TransformImpurity(qm, zm: LongInt; const nw: TBlkGrid; const dop, nop: TMatGrid; var dn, nn: TMatGrid);
var
  q, z, s, oq, oz, o, m, op, mp, nn0, nt, i, j, k, a: LongInt;
  t: TMat;
  acc: Double;
begin
  for q := 0 to qm do
    for z := -zm to zm do
    begin
      SetLength(dn[q][z + zm], 0);
      SetLength(nn[q][z + zm], 0);
      nn0 := nw[q][z + zm].n;
      if nn0 = 0 then Continue;
      SetLength(nn[q][z + zm], nn0 + 1, nn0 + 1);
      for i := 1 to nn0 do for j := 1 to nn0 do nn[q][z + zm][i][j] := 0.0;
      for s := 0 to 3 do
      begin
        m := nw[q][z + zm].len[s];
        if m = 0 then Continue;
        o := nw[q][z + zm].off[s];
        oq := q - SQ[s];
        oz := z - SZ[s];
        SetLength(t, 0);
        SetLength(t, m + 1, nn0 + 1);
        for i := 1 to m do
          for j := 1 to nn0 do
          begin
            acc := 0.0;
            for k := 1 to m do acc := acc + nop[oq][oz + zm][i][k] * nw[q][z + zm].v[o + k][j];
            t[i][j] := acc;
          end;
        for a := 1 to nn0 do
          for j := 1 to nn0 do
          begin
            acc := 0.0;
            for i := 1 to m do acc := acc + nw[q][z + zm].v[o + i][a] * t[i][j];
            nn[q][z + zm][a][j] := nn[q][z + zm][a][j] + acc;
          end;
      end;
      if (q + 1 > qm) or (z + 1 > zm) then Continue;
      nt := nw[q + 1][z + 1 + zm].n;
      if nt = 0 then Continue;
      SetLength(dn[q][z + zm], nt + 1, nn0 + 1);
      for i := 1 to nt do for j := 1 to nn0 do dn[q][z + zm][i][j] := 0.0;
      for s := 0 to 3 do
      begin
        m := nw[q][z + zm].len[s];
        mp := nw[q + 1][z + 1 + zm].len[s];
        if (m = 0) or (mp = 0) then Continue;
        oq := q - SQ[s];
        oz := z - SZ[s];
        if Length(dop[oq][oz + zm]) = 0 then Continue;
        o := nw[q][z + zm].off[s];
        op := nw[q + 1][z + 1 + zm].off[s];
        SetLength(t, 0);
        SetLength(t, mp + 1, nn0 + 1);
        for i := 1 to mp do
          for j := 1 to nn0 do
          begin
            acc := 0.0;
            for k := 1 to m do acc := acc + dop[oq][oz + zm][i][k] * nw[q][z + zm].v[o + k][j];
            t[i][j] := acc;
          end;
        for a := 1 to nt do
          for j := 1 to nn0 do
          begin
            acc := 0.0;
            for i := 1 to mp do acc := acc + nw[q + 1][z + 1 + zm].v[op + i][a] * t[i][j];
            dn[q][z + zm][a][j] := dn[q][z + zm][a][j] + PAR[s] * acc;
          end;
      end;
    end;
end;

{$POP}

procedure Append(var x: TVec; var n: LongInt; v: Double);
begin
  if n + 1 >= Length(x) then SetLength(x, 2 * Length(x) + 16);
  Inc(n);
  x[n] := v;
end;

{ The ground multiplet of step n and its poles (HF-L3-9): window sums, and the poles patched into om, wt. }
procedure ImpurityPoles(qm, zm: LongInt; const nw: TBlkGrid; const dn, nn: TMatGrid; shift, lam: Double;
                        n, nmax, firstuse: LongInt; out ground: LongInt; out ndv: Double; var ws: array of Double;
                        var om, wt: TVec; var np: LongInt);
var
  pe, pw, he, hw: TVec;
  npp, nh, q, z, k, r, i: LongInt;
  lo, hi, scale, e: Double;
begin
  SetLength(pe, 16); SetLength(pw, 16); SetLength(he, 16); SetLength(hw, 16);
  npp := 0;
  nh := 0;
  r := 0;
  ground := 0;
  ndv := 0.0;
  for q := 0 to qm do
    for z := -zm to zm do
      for k := 1 to nw[q][z + zm].n do
      begin
        if nw[q][z + zm].e[k] - shift > 0.5 * DEGEN_TOL then Continue;
        Inc(ground);
        ndv := ndv + nn[q][z + zm][k][k];
        if Length(dn[q][z + zm]) > 0 then                       { d+ |g>: into (q + 1, z + 1) }
          for r := 1 to nw[q + 1][z + 1 + zm].n do
          begin
            Append(pe, npp, nw[q + 1][z + 1 + zm].e[r] - shift);
            Dec(npp);
            Append(pw, npp, Sqr(dn[q][z + zm][r][k]));
          end;
        if (q >= 1) and (z - 1 >= -zm) then
          if Length(dn[q - 1][z - 1 + zm]) > 0 then             { d |g>: <r|d|g> = <g|d+|r> }
            for r := 1 to nw[q - 1][z - 1 + zm].n do
            begin
              Append(he, nh, nw[q - 1][z - 1 + zm].e[r] - shift);
              Dec(nh);
              Append(hw, nh, Sqr(dn[q - 1][z - 1 + zm][k][r]));
            end;
      end;
  ndv := ndv / ground;
  for i := 1 to npp do pw[i] := pw[i] / ground;
  for i := 1 to nh do hw[i] := hw[i] / ground;
  for i := 0 to 3 do ws[i] := 0.0;
  for i := 1 to npp do
    if (pe[i] >= X_WINDOW) and (pe[i] < X_WINDOW * lam) then
    begin
      ws[0] := ws[0] + pw[i];
      ws[1] := ws[1] + pw[i] * pe[i];
    end;
  for i := 1 to nh do
    if (he[i] >= X_WINDOW) and (he[i] < X_WINDOW * lam) then
    begin
      ws[2] := ws[2] + hw[i];
      ws[3] := ws[3] + hw[i] * he[i];
    end;
  if (nmax - n) mod 2 <> 0 then Exit;
  lo := X_WINDOW;
  hi := X_WINDOW * lam;
  if n = nmax then lo := 0.5 * DEGEN_TOL;
  if n = firstuse then hi := 1.0e300;
  scale := Exp(-((n - 1) / 2.0) * Ln(lam));
  for i := 1 to npp do
  begin
    e := pe[i];
    if (e >= lo) and (e < hi) then
    begin
      Append(om, np, e * scale);
      Dec(np);
      Append(wt, np, pw[i]);
    end;
  end;
  for i := 1 to nh do
  begin
    e := he[i];
    if (e >= lo) and (e < hi) then
    begin
      Append(om, np, -e * scale);
      Dec(np);
      Append(wt, np, hw[i]);
    end;
  end;
end;

procedure NrgCore(eps_d, u, gamma, lam: Double; nmax: LongInt; emax: Double; cap: LongInt; impurity: Boolean;
                  nlow: LongInt; out tchi: TVec; out nstates, nkept: TIntArr; out elow: TMat;
                  dyn: Boolean; out ground: TIntArr; out nd: TVec; out wsum: TMat; out om, wt: TVec; out np: LongInt);
var
  dop, nop, dn, nn: TMatGrid;
  ws: array[0..3] of Double;
  firstuse, gq: LongInt;
  ndq: Double;
  qm, zm, q, z, s, n, first, ntot, k, i, nk, spin, dz, a, b: LongInt;
  old, nw: TBlkGrid;
  fd, nf: array[0..1] of TMatGrid;
  alle, allz, es: TVec;
  hop, shift, ecut, w, zsum, s1, s2: Double;
  e0: array[0..3] of Double;
begin
  qm := 2 * (nmax + 3);
  zm := nmax + 3;
  SetLength(old, qm + 1, 2 * zm + 1);
  SetLength(nw, qm + 1, 2 * zm + 1);
  for spin := 0 to 1 do
  begin
    SetLength(fd[spin], qm + 1, 2 * zm + 1);
    SetLength(nf[spin], qm + 1, 2 * zm + 1);
  end;
  for q := 0 to qm do
    for z := 0 to 2 * zm do
    begin
      old[q][z].n := 0;
      nw[q][z].n := 0;
    end;
  dyn := dyn and impurity;
  SetLength(dop, qm + 1, 2 * zm + 1);
  SetLength(nop, qm + 1, 2 * zm + 1);
  SetLength(dn, qm + 1, 2 * zm + 1);
  SetLength(nn, qm + 1, 2 * zm + 1);
  SetLength(ground, nmax + 1);
  SetLength(nd, nmax + 1);
  SetLength(wsum, 5, nmax + 1);
  SetLength(om, 16);
  SetLength(wt, 16);
  np := 0;
  firstuse := nmax mod 2;
  SetLength(tchi, nmax + 1);
  SetLength(nstates, nmax + 1);
  SetLength(nkept, nmax + 1);
  SetLength(elow, nlow + 1, nmax + 1);
  for i := 1 to nlow do for n := 0 to nmax do elow[i][n] := 0.0;
  if impurity then
  begin
    e0[0] := 0.0 / lam;
    e0[1] := eps_d / lam;
    e0[2] := eps_d / lam;
    e0[3] := (2.0 * eps_d + u) / lam;
  end
  else
    for s := 0 to 3 do e0[s] := 0.0;
  for s := 0 to 3 do
  begin
    old[SQ[s]][SZ[s] + zm].n := 1;
    SetLength(old[SQ[s]][SZ[s] + zm].e, 2);
    old[SQ[s]][SZ[s] + zm].e[1] := e0[s];
  end;
  SetLength(fd[0][0][zm], 2, 2);       fd[0][0][zm][1][1] := 1.0;        { c+_up |0> = |up> }
  SetLength(fd[0][1][-1 + zm], 2, 2);  fd[0][1][-1 + zm][1][1] := 1.0;   { c+_up |dn> = |updown> }
  SetLength(fd[1][0][zm], 2, 2);       fd[1][0][zm][1][1] := 1.0;        { c+_dn |0> = |dn> }
  SetLength(fd[1][1][1 + zm], 2, 2);   fd[1][1][1 + zm][1][1] := -1.0;   { c+_dn |up> = -|updown> }
  if dyn then
  begin
    SetLength(dop[0][zm], 2, 2);       dop[0][zm][1][1] := 1.0;          { d+_up on the impurity alone }
    SetLength(dop[1][-1 + zm], 2, 2);  dop[1][-1 + zm][1][1] := 1.0;
    for s := 0 to 3 do
    begin
      SetLength(nop[SQ[s]][SZ[s] + zm], 2, 2);
      nop[SQ[s]][SZ[s] + zm][1][1] := SQ[s];                             { n_d = Q of the impurity alone }
    end;
  end;
  first := 0;
  if not impurity then
  begin
    tchi[0] := 0.125;
    nstates[0] := 4;
    nkept[0] := 4;
    first := 1;
  end;
  for n := first to nmax do
  begin
    if impurity and (n = 0) then hop := ImpurityCoupling(gamma)
    else hop := WilsonHopping(n - 1, lam);
    AddSite(qm, zm, old, fd, Exp(((n - 1) / 2.0) * Ln(lam)) * hop, Sqrt(lam), nw, nf);
    if dyn then TransformImpurity(qm, zm, nw, dop, nop, dn, nn);
    ntot := 0;
    for q := 0 to qm do for z := 0 to 2 * zm do ntot := ntot + nw[q][z].n;
    SetLength(alle, ntot + 1);
    SetLength(allz, ntot + 1);
    i := 0;
    for q := 0 to qm do
      for z := -zm to zm do
        for k := 1 to nw[q][z + zm].n do
        begin
          Inc(i);
          alle[i] := nw[q][z + zm].e[k];
          allz[i] := z / 2.0;
        end;
    shift := alle[1];
    for i := 2 to ntot do if alle[i] < shift then shift := alle[i];
    zsum := 0.0;
    s1 := 0.0;
    s2 := 0.0;
    for i := 1 to ntot do
    begin
      w := Exp(-BETA_BAR * (alle[i] - shift));
      zsum := zsum + w;
      s1 := s1 + w * allz[i];
      s2 := s2 + w * allz[i] * allz[i];
    end;
    tchi[n] := s2 / zsum - Sqr(s1 / zsum);
    SetLength(es, ntot + 1);
    for i := 1 to ntot do es[i] := alle[i] - shift;
    HeapSort(ntot, es);
    k := 0;
    for i := 1 to ntot do if es[i] <= emax then Inc(k);
    if (cap > 0) and (k > cap) then k := cap;
    if k < 1 then k := 1;
    while (k < ntot) and (es[k + 1] - es[k] < DEGEN_TOL) do Inc(k);
    ecut := es[k];
    nstates[n] := ntot;
    nkept[n] := k;
    for i := 1 to nlow do if i <= ntot then elow[i][n] := es[i];
    if dyn then
    begin
      ImpurityPoles(qm, zm, nw, dn, nn, shift, lam, n, nmax, firstuse, gq, ndq, ws, om, wt, np);
      ground[n] := gq;
      nd[n] := ndq;
      for i := 0 to 3 do wsum[i + 1][n] := ws[i];
    end;
    for q := 0 to qm do
      for z := 0 to 2 * zm do
      begin
        old[q][z].n := 0;
        SetLength(old[q][z].e, 0);
        if nw[q][z].n = 0 then Continue;
        nk := 0;
        { margin of half the gap the cut lies in: on i386 the x87 unit evaluates e - shift in extended precision,
          and without it the highest kept state of a block could miss the cut by one ulp (station, 2026-11-28) }
        for i := 1 to nw[q][z].n do if nw[q][z].e[i] - shift <= ecut + 0.5 * DEGEN_TOL then Inc(nk);
        old[q][z].n := nk;
        if nk > 0 then
        begin
          SetLength(old[q][z].e, nk + 1);
          for i := 1 to nk do old[q][z].e[i] := nw[q][z].e[i] - shift;
        end;
      end;
    for spin := 0 to 1 do
    begin
      if spin = 0 then dz := 1 else dz := -1;
      for q := 0 to qm do
        for z := -zm to zm do
        begin
          SetLength(fd[spin][q][z + zm], 0);
          if Length(nf[spin][q][z + zm]) = 0 then Continue;
          if (old[q][z + zm].n = 0) or (old[q + 1][z + dz + zm].n = 0) then Continue;
          SetLength(fd[spin][q][z + zm], old[q + 1][z + dz + zm].n + 1, old[q][z + zm].n + 1);
          for a := 1 to old[q + 1][z + dz + zm].n do
            for b := 1 to old[q][z + zm].n do
              fd[spin][q][z + zm][a][b] := nf[spin][q][z + zm][a][b];
        end;
    end;
    if dyn then
      for q := 0 to qm do
        for z := -zm to zm do
        begin
          SetLength(dop[q][z + zm], 0);
          SetLength(nop[q][z + zm], 0);
          if old[q][z + zm].n = 0 then Continue;
          SetLength(nop[q][z + zm], old[q][z + zm].n + 1, old[q][z + zm].n + 1);
          for a := 1 to old[q][z + zm].n do
            for b := 1 to old[q][z + zm].n do nop[q][z + zm][a][b] := nn[q][z + zm][a][b];
          if Length(dn[q][z + zm]) = 0 then Continue;
          if old[q + 1][z + 1 + zm].n = 0 then Continue;
          SetLength(dop[q][z + zm], old[q + 1][z + 1 + zm].n + 1, old[q][z + zm].n + 1);
          for a := 1 to old[q + 1][z + 1 + zm].n do
            for b := 1 to old[q][z + zm].n do dop[q][z + zm][a][b] := dn[q][z + zm][a][b];
        end;
  end;
end;

procedure NrgRun(eps_d, u, gamma, lam: Double; nmax: LongInt; emax: Double; cap: LongInt; impurity: Boolean;
                 nlow: LongInt; out tchi: TVec; out nstates, nkept: TIntArr; out elow: TMat);
var
  g: TIntArr;
  d, om, wt: TVec;
  ws: TMat;
  np: LongInt;
begin
  NrgCore(eps_d, u, gamma, lam, nmax, emax, cap, impurity, nlow, tchi, nstates, nkept, elow, False, g, d, ws, om, wt, np);
end;

procedure NrgSpectral(eps_d, u, gamma, lam: Double; nmax: LongInt; emax: Double; cap: LongInt;
                      out ground: TIntArr; out nd: TVec; out wsum: TMat; out om, wt: TVec; out np: LongInt);
var
  tchi: TVec;
  ns, nk: TIntArr;
  el: TMat;
begin
  NrgCore(eps_d, u, gamma, lam, nmax, emax, cap, True, 1, tchi, ns, nk, el, True, ground, nd, wsum, om, wt, np);
end;

{ A(omega) = sum_p w_p exp(-b^2/4) / (b |p| sqrt(pi)) exp(-(ln(omega/p)/b)^2) for omega p > 0 (HF-L3-9). }
function Broaden(omega: Double; np: LongInt; const om, wt: TVec; b: Double): Double;
var
  i: LongInt;
begin
  Result := 0.0;
  for i := 1 to np do
  begin
    if om[i] * omega <= 0.0 then Continue;
    Result := Result + wt[i] * Exp(-b * b / 4.0) / (b * Abs(om[i]) * Sqrt(PI_)) * Exp(-Sqr(Ln(omega / om[i]) / b));
  end;
end;

{ The broadened A averaged over one log-period (a factor L^2) around +-w0, divided by exp(-b^2/4). }
function ASmoothed(np: LongInt; const om, wt: TVec; w0, lam, b: Double): Double;
const
  NPTS = 120;
var
  i: LongInt;
  w: Double;
begin
  Result := 0.0;
  for i := 0 to NPTS - 1 do
  begin
    w := w0 * Exp(-Ln(lam) + i * (2.0 * Ln(lam) / NPTS));
    Result := Result + 0.5 * (Broaden(w, np, om, wt, b) + Broaden(-w, np, om, wt, b));
  end;
  Result := Result / NPTS * Exp(b * b / 4.0);
end;

procedure ImpuritySusceptibility(eps_d, u, gamma, lam: Double; nmax: LongInt; emax: Double; cap: LongInt;
                                 nlow: LongInt; out t, tchiImp: TVec; out elow: TMat; out nstates, nkept: TIntArr);
var
  tf: TVec;
  ef: TMat;
  nsf, nkf: TIntArr;
  n: LongInt;
begin
  NrgRun(eps_d, u, gamma, lam, nmax, emax, cap, True, nlow, tchiImp, nstates, nkept, elow);
  NrgRun(0.0, 0.0, 0.0, lam, nmax, emax, cap, False, nlow, tf, nsf, nkf, ef);
  SetLength(t, nmax + 1);
  for n := 0 to nmax do
  begin
    t[n] := Exp(-((n - 1) / 2.0) * Ln(lam)) / BETA_BAR;
    tchiImp[n] := tchiImp[n] - tf[n];
  end;
end;

procedure KondoTemperatureWilson(nmax: LongInt; const t, tc: TVec; out tk: Double; out ok: Boolean);
var
  ta, ca: TVec;
  x: Double;
  n, k: LongInt;
begin
  SetLength(ta, nmax + 1);
  SetLength(ca, nmax + 1);
  for n := 1 to nmax do
  begin
    ta[n] := Sqrt(t[n - 1] * t[n]);
    ca[n] := (tc[n - 1] + tc[n]) / 2.0;
  end;
  ok := False;
  tk := 0.0;
  for k := nmax downto 2 do
    if (ca[k] < TK_LEVEL) and (TK_LEVEL <= ca[k - 1]) then
    begin
      x := (ca[k - 1] - TK_LEVEL) / (ca[k - 1] - ca[k]);
      tk := Exp(Ln(ta[k - 1]) + x * (Ln(ta[k]) - Ln(ta[k - 1])));
      ok := True;
      Exit;
    end;
end;

end.
