{ hf_ed.pas -- heavy-fermions reference, level L0: exact diagonalisation of small
  fermionic clusters (Hubbard and Anderson models on a few sites), Pascal.

  The canonical numbers are those of the Python oracle shared/physics/hf_ed.py; this
  unit reproduces them with its own arithmetic, line for line with the Fortran module
  backends/fortran/src/hf_ed.f90: the Fock-space Hamiltonian is built element by
  element and diagonalised by cyclic Jacobi rotations written out below.

  Model (shared/canonical-equations/hf-l0-two-site-models.md, HF-L0-1):
    H = sum_(i <> j, s) h_ij c+_is c_js + sum_(i, s) eps_i n_is + sum_i U_i n_iu n_id

  Conventions (shared with the oracle and the Fortran backend):
    * mode m = 2*(i-1) + s for site i = 1..L, spin s = 0 (up) or 1 (down); bit m of a
      Fock state is the occupation of mode m;
    * ordering sign of c_m and c+_m: (-1)^(number of occupied modes below m);
    * a sector (N, 2Sz) lists its states in increasing bit-mask order;
    * Green's function of mode 0 (site 1, spin up): addition poles E_n(N+1) - E_0,
      removal poles E_0 - E_m(N-1), weights |<n|c+_0|0>|^2 and |<m|c_0|0>|^2;
      poles closer than POLE_MERGE are merged, weights below POLE_DROP dropped.

  Arrays are 1-based as in the Fortran module (index 0 of each dynamic array unused).

  License: Apache-2.0. ASCII-only source. }

unit hf_ed;

{$mode objfpc}{$H+}

interface

const
  MAX_SITE = 6;
  POLE_MERGE = 1.0e-8;
  POLE_DROP = 1.0e-10;

type
  TVec = array of Double;
  TMat = array of array of Double;
  TIntVec = array of LongInt;

  THFModel = record
    nsite: LongInt;
    h: array[1..MAX_SITE, 1..MAX_SITE] of Double;
    eps: array[1..MAX_SITE] of Double;
    u: array[1..MAX_SITE] of Double;
  end;

  THFSector = record
    nel, twosz, ndim: LongInt;
    states: TIntVec;      { states[1..ndim] }
    energies: TVec;       { energies[1..ndim], ascending }
    vectors: TMat;        { vectors[k][n]: component k of eigenvector n }
  end;

  TSiteVec = array[1..MAX_SITE] of Double;
  TSiteMat = array[1..MAX_SITE, 1..MAX_SITE] of Double;

procedure ClearModel(var m: THFModel);
procedure SectorStates(nsite, nel, twosz: LongInt; out states: TIntVec; out ndim: LongInt);
procedure Hamiltonian(const m: THFModel; const states: TIntVec; ndim: LongInt; out hmat: TMat);
procedure JacobiEigen(var a: TMat; n: LongInt; out d: TVec; out v: TMat; out nsweep: LongInt);
procedure Diagonalise(const m: THFModel; nel, twosz: LongInt; out sec: THFSector);
procedure GroundState(const m: THFModel; nel, twosz: LongInt; out e0, gap: Double;
                      out spectrum: TVec; out docc: TSiteVec; out szsz: TSiteMat;
                      out poles: TMat; out npole: LongInt; out ok: Boolean);
procedure GreenPoles(const m: THFModel; const sec: THFSector; out poles: TMat; out npole: LongInt);

implementation

{ -- Fock space ------------------------------------------------------------------- }

function Bit(state, m: LongInt): Boolean;
begin
  Bit := ((state shr m) and 1) = 1;
end;

function BitCount(x: LongInt): LongInt;
var
  c: LongInt;
begin
  c := 0;
  while x <> 0 do
  begin
    c := c + (x and 1);
    x := x shr 1;
  end;
  BitCount := c;
end;

{ Number of spin-up electrons: the occupied even modes. }
function NupOf(state: LongInt): LongInt;
var
  m, c: LongInt;
begin
  c := 0;
  m := 0;
  while m <= 2 * MAX_SITE - 1 do
  begin
    if Bit(state, m) then c := c + 1;
    m := m + 2;
  end;
  NupOf := c;
end;

{ (-1)^(number of occupied modes below mode m) }
function SignBelow(state, m: LongInt): Double;
begin
  if Odd(BitCount(state and ((1 shl m) - 1))) then SignBelow := -1.0
  else SignBelow := 1.0;
end;

procedure ClearModel(var m: THFModel);
var
  i, j: LongInt;
begin
  m.nsite := 0;
  for i := 1 to MAX_SITE do
  begin
    m.eps[i] := 0.0;
    m.u[i] := 0.0;
    for j := 1 to MAX_SITE do m.h[i, j] := 0.0;
  end;
end;

{ The states of sector (nel, twosz) of an L-site cluster, increasing bit mask. }
procedure SectorStates(nsite, nel, twosz: LongInt; out states: TIntVec; out ndim: LongInt);
var
  s, nu, pass: LongInt;
begin
  ndim := 0;
  states := nil;
  for pass := 1 to 2 do
  begin
    if pass = 2 then SetLength(states, ndim + 1);
    ndim := 0;
    for s := 0 to (1 shl (2 * nsite)) - 1 do
    begin
      if BitCount(s) <> nel then continue;
      nu := NupOf(s);
      if nu - (nel - nu) <> twosz then continue;
      ndim := ndim + 1;
      if pass = 2 then states[ndim] := s;
    end;
  end;
end;

{ Dense Hamiltonian of one sector, rows and columns in the order of states. }
procedure Hamiltonian(const m: THFModel; const states: TIntVec; ndim: LongInt; out hmat: TMat);
var
  index: TIntVec;
  k, i, j, spin, s, s1, s2, mi, mj, nu, nd: LongInt;
  diag, sg: Double;
begin
  index := nil;
  SetLength(index, 1 shl (2 * m.nsite));
  for k := 0 to High(index) do index[k] := 0;
  for k := 1 to ndim do index[states[k]] := k;
  hmat := nil;
  SetLength(hmat, ndim + 1, ndim + 1);
  for i := 0 to ndim do
    for j := 0 to ndim do hmat[i][j] := 0.0;
  for k := 1 to ndim do
  begin
    s := states[k];
    diag := 0.0;
    for i := 1 to m.nsite do
    begin
      nu := Ord(Bit(s, 2 * (i - 1)));
      nd := Ord(Bit(s, 2 * (i - 1) + 1));
      diag := diag + m.eps[i] * (nu + nd) + m.u[i] * (nu * nd);
    end;
    hmat[k][k] := diag;
    for i := 1 to m.nsite do
      for j := 1 to m.nsite do
      begin
        if (i = j) or (m.h[i, j] = 0.0) then continue;
        for spin := 0 to 1 do
        begin
          mj := 2 * (j - 1) + spin;
          mi := 2 * (i - 1) + spin;
          if not Bit(s, mj) then continue;          { c_j annihilates nothing }
          sg := SignBelow(s, mj);
          s1 := s and not (1 shl mj);
          if Bit(s1, mi) then continue;             { c+_i: mode already occupied }
          sg := sg * SignBelow(s1, mi);
          s2 := s1 or (1 shl mi);
          hmat[index[s2]][k] := hmat[index[s2]][k] + m.h[i, j] * sg;
        end;
      end;
  end;
end;

{ -- eigenvalues -------------------------------------------------------------------- }

{ Eigenvalues d (ascending) and eigenvectors (v[k][n]: component k of vector n) of the
  real symmetric matrix a[1..n][1..n] by cyclic Jacobi rotations; the upper triangle
  of a is destroyed.

  Reference: Press, Flannery, Teukolsky & Vetterling (1986), Numerical Recipes in
             Pascal, S11.1, eqs. 11.1.8 (rotation angle, smaller root t),
             11.1.14-11.1.18 (updates written with tau = s/(1+c)); Rutishauser (1971),
             the threshold strategy of the first three sweeps and the accumulation of
             the diagonal increments.
  Convention: each rotation zeroes a[p][q]; after the fourth sweep an off-diagonal
             element negligible against both diagonal elements is set to zero.
  Complexity: O(n^3) per sweep; quadratic convergence, typically 6-10 sweeps. }
procedure JacobiEigen(var a: TMat; n: LongInt; out d: TVec; out v: TMat; out nsweep: LongInt);
var
  b, z: TVec;
  off, tresh, g, h, theta, t, c, s, tau, w: Double;
  p, q, j, k: LongInt;

  procedure Rotate(var x, y: Double);
  var
    gx, hy: Double;
  begin
    gx := x;
    hy := y;
    x := gx - s * (hy + gx * tau);
    y := hy + s * (gx - hy * tau);
  end;

begin
  d := nil; v := nil; b := nil; z := nil;
  SetLength(d, n + 1);
  SetLength(b, n + 1);
  SetLength(z, n + 1);
  SetLength(v, n + 1, n + 1);
  for p := 1 to n do
  begin
    for q := 1 to n do v[p][q] := 0.0;
    v[p][p] := 1.0;
    d[p] := a[p][p];
    b[p] := d[p];
    z[p] := 0.0;
  end;
  nsweep := 0;
  while True do
  begin
    off := 0.0;
    for p := 1 to n - 1 do
      for q := p + 1 to n do off := off + Abs(a[p][q]);
    if off = 0.0 then break;
    nsweep := nsweep + 1;
    if nsweep > 100 then
    begin
      WriteLn('JacobiEigen: no convergence in 100 sweeps');
      Halt(2);
    end;
    if nsweep < 4 then tresh := 0.2 * off / (n * n)
    else tresh := 0.0;
    for p := 1 to n - 1 do
      for q := p + 1 to n do
      begin
        g := 100.0 * Abs(a[p][q]);
        if (nsweep > 4) and (Abs(d[p]) + g = Abs(d[p])) and (Abs(d[q]) + g = Abs(d[q])) then
          a[p][q] := 0.0
        else if Abs(a[p][q]) > tresh then
        begin
          h := d[q] - d[p];
          if Abs(h) + g = Abs(h) then
            t := a[p][q] / h
          else
          begin
            theta := 0.5 * h / a[p][q];
            t := 1.0 / (Abs(theta) + Sqrt(1.0 + theta * theta));
            if theta < 0.0 then t := -t;
          end;
          c := 1.0 / Sqrt(1.0 + t * t);
          s := t * c;
          tau := s / (1.0 + c);
          h := t * a[p][q];
          z[p] := z[p] - h;
          z[q] := z[q] + h;
          d[p] := d[p] - h;
          d[q] := d[q] + h;
          a[p][q] := 0.0;
          for j := 1 to p - 1 do Rotate(a[j][p], a[j][q]);
          for j := p + 1 to q - 1 do Rotate(a[p][j], a[j][q]);
          for j := q + 1 to n do Rotate(a[p][j], a[q][j]);
          for j := 1 to n do Rotate(v[j][p], v[j][q]);
        end;
      end;
    for p := 1 to n do
    begin
      b[p] := b[p] + z[p];
      d[p] := b[p];
      z[p] := 0.0;
    end;
  end;
  { ascending order, eigenvectors along (selection sort) }
  for p := 1 to n - 1 do
  begin
    k := p;
    for j := p + 1 to n do
      if d[j] < d[k] then k := j;
    if k <> p then
    begin
      w := d[p]; d[p] := d[k]; d[k] := w;
      for j := 1 to n do
      begin
        w := v[j][p]; v[j][p] := v[j][k]; v[j][k] := w;
      end;
    end;
  end;
end;

procedure Diagonalise(const m: THFModel; nel, twosz: LongInt; out sec: THFSector);
var
  hmat: TMat;
  nsweep: LongInt;
begin
  sec.nel := nel;
  sec.twosz := twosz;
  sec.ndim := 0;
  sec.states := nil;
  sec.energies := nil;
  sec.vectors := nil;
  if (nel < 0) or (nel > 2 * m.nsite) then exit;
  SectorStates(m.nsite, nel, twosz, sec.states, sec.ndim);
  if sec.ndim = 0 then exit;
  Hamiltonian(m, sec.states, sec.ndim, hmat);
  JacobiEigen(hmat, sec.ndim, sec.energies, sec.vectors, nsweep);
end;

{ -- ground state and observables ---------------------------------------------------- }

{ Ground state of sector (nel, twosz), which must be non-degenerate (gap > 1e-8):
  energy, gap, the whole sector spectrum, <n_iu n_id>, <Sz_i Sz_j>, and the Lehmann
  poles of the mode-0 Green's function. ok = False if degenerate or empty. }
procedure GroundState(const m: THFModel; nel, twosz: LongInt; out e0, gap: Double;
                      out spectrum: TVec; out docc: TSiteVec; out szsz: TSiteMat;
                      out poles: TMat; out npole: LongInt; out ok: Boolean);
var
  sec: THFSector;
  p, szi, szj: Double;
  k, i, j, s: LongInt;
begin
  for i := 1 to MAX_SITE do
  begin
    docc[i] := 0.0;
    for j := 1 to MAX_SITE do szsz[i, j] := 0.0;
  end;
  e0 := 0.0;
  gap := 0.0;
  npole := 0;
  spectrum := nil;
  poles := nil;
  Diagonalise(m, nel, twosz, sec);
  ok := sec.ndim > 0;
  if not ok then exit;
  SetLength(spectrum, sec.ndim + 1);
  for k := 1 to sec.ndim do spectrum[k] := sec.energies[k];
  e0 := sec.energies[1];
  gap := 1.0e300;
  if sec.ndim > 1 then gap := sec.energies[2] - sec.energies[1];
  ok := gap > 1.0e-8;
  if not ok then exit;
  for k := 1 to sec.ndim do
  begin
    s := sec.states[k];
    p := Sqr(sec.vectors[k][1]);
    for i := 1 to m.nsite do
    begin
      if Bit(s, 2 * (i - 1)) and Bit(s, 2 * (i - 1) + 1) then docc[i] := docc[i] + p;
      szi := 0.5 * (Ord(Bit(s, 2 * (i - 1))) - Ord(Bit(s, 2 * (i - 1) + 1)));
      for j := 1 to m.nsite do
      begin
        szj := 0.5 * (Ord(Bit(s, 2 * (j - 1))) - Ord(Bit(s, 2 * (j - 1) + 1)));
        szsz[i, j] := szsz[i, j] + p * szi * szj;
      end;
    end;
  end;
  GreenPoles(m, sec, poles, npole);
end;

{ Lehmann poles (poles[k][1] = omega, poles[k][2] = weight) of the Green's function of
  mode 0 (site 1, spin up) from the ground state (column 1) of sec, ascending in
  omega, merged and dropped as described in the unit header. }
procedure GreenPoles(const m: THFModel; const sec: THFSector; out poles: TMat; out npole: LongInt);
var
  tgt: THFSector;
  raw: TMat;
  phi: TVec;
  index: TIntVec;
  amp, sg, e0, w1, w2: Double;
  nraw, dn, k, n, s, s2, mm, j: LongInt;
begin
  e0 := sec.energies[1];
  raw := nil; phi := nil; index := nil; poles := nil;
  SetLength(raw, 2 * (1 shl (2 * m.nsite)) + 1, 3);
  SetLength(index, 1 shl (2 * m.nsite));
  nraw := 0;
  dn := 1;
  while dn >= -1 do
  begin
    Diagonalise(m, sec.nel + dn, sec.twosz + dn, tgt);
    if tgt.ndim > 0 then
    begin
      for k := 0 to High(index) do index[k] := 0;
      for k := 1 to tgt.ndim do index[tgt.states[k]] := k;
      SetLength(phi, tgt.ndim + 1);
      for k := 0 to tgt.ndim do phi[k] := 0.0;
      for k := 1 to sec.ndim do
      begin
        s := sec.states[k];
        if (dn = 1) = Bit(s, 0) then continue;   { c+_0 needs mode 0 empty, c_0 occupied }
        sg := SignBelow(s, 0);                    { = +1 for mode 0; kept for the record }
        if dn = 1 then s2 := s or 1 else s2 := s and not 1;
        phi[index[s2]] := phi[index[s2]] + sg * sec.vectors[k][1];
      end;
      for n := 1 to tgt.ndim do
      begin
        amp := 0.0;
        for mm := 1 to tgt.ndim do amp := amp + tgt.vectors[mm][n] * phi[mm];
        nraw := nraw + 1;
        if dn = 1 then raw[nraw][1] := tgt.energies[n] - e0
        else raw[nraw][1] := e0 - tgt.energies[n];
        raw[nraw][2] := amp * amp;
      end;
    end;
    dn := dn - 2;
  end;
  { sort by omega (insertion sort), merge, drop }
  for k := 2 to nraw do
  begin
    w1 := raw[k][1];
    w2 := raw[k][2];
    j := k - 1;
    while (j >= 1) and (raw[j][1] > w1) do
    begin
      raw[j + 1][1] := raw[j][1];
      raw[j + 1][2] := raw[j][2];
      j := j - 1;
    end;
    raw[j + 1][1] := w1;
    raw[j + 1][2] := w2;
  end;
  SetLength(poles, nraw + 1, 3);
  npole := 0;
  for k := 1 to nraw do
  begin
    if (npole > 0) and (raw[k][1] - poles[npole][1] < POLE_MERGE) then
      poles[npole][2] := poles[npole][2] + raw[k][2]
    else
    begin
      npole := npole + 1;
      poles[npole][1] := raw[k][1];
      poles[npole][2] := raw[k][2];
    end;
  end;
  j := 0;
  for k := 1 to npole do
    if poles[k][2] >= POLE_DROP then
    begin
      j := j + 1;
      poles[j][1] := poles[k][1];
      poles[j][2] := poles[k][2];
    end;
  npole := j;
end;

end.
