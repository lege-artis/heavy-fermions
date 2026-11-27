{ hf_mf.pas -- heavy-fermions reference, level L1: the Anderson impurity in unrestricted
  Hartree-Fock (Anderson 1961), Pascal.

  The canonical numbers are those of the Python oracle shared/physics/hf_mf.py; this unit
  reproduces them with its own arithmetic, line for line with the Fortran module
  backends/fortran/src/hf_mf.f90: Gauss-Legendre nodes by Newton's method, the
  imaginary-axis occupation as a written-out sum, the self-consistency by a scan and
  bisection, the split-off states by bisection, and the discrete bath with the Jacobi
  solver of level L0 (unit hf_ed).

  Model (shared/canonical-equations/hf-l1-anderson-hartree-fock.md, HF-L1-1, HF-L1-2):
    each spin s sees the level E_s = eps_d + U n_(-s); its occupation n_s = F(E_s).
    Continuum bath, hybridisation width Delta = pi rho0 V^2, band half-width D
    (D = 0: infinitely wide band). Discrete bath: site 1 = impurity, sites 2..L bath.

  Conventions (shared with the oracle and the Fortran backend):
    * F(E) = 1/2 - (E/pi) int_0^inf dnu / ((nu + g(nu))^2 + E^2),        (HF-L1-4)
      g = Delta (wide), (2 Delta/pi) atan(D/nu) (flat); nu = c t/(1-t), c = sqrt(Delta^2+E^2),
      NQ-point Gauss-Legendre rule on (0, 1);
    * roots of g(x) = n_d(eps_d + U n_u(eps_d + U x)) - x, x = n_down, scanned at
      x_j = j/NSCAN and bisected to adjacent doubles (at most NBISECT halvings);
    * split-off state above the band at omega = D + s, bisection in y = ln s between
      s = S_MIN*D and D + |E| + 2 Delta; the state below the band is the mirror image of
      the upper state of the level -E. Reported: s and the weight Z.

  License: Apache-2.0. ASCII-only source. }

unit hf_mf;

{$mode objfpc}{$H+}

interface

uses
  hf_ed;

const
  NQ = 160;
  NSCAN = 1001;
  NBISECT = 200;
  { an end of [0, 1] is a root when |g| <= END_TOL there: the occupation of an empty or full spin
    species is 0 or 1 only to a few ulp, and the side of zero differs between LAPACK builds }
  END_TOL = 64.0 * 2.220446049250313e-16;
  MAX_BATH = 8;
  MAX_ROOT = 8;
  S_MIN = 1.0e-300;

type
  THFProblem = record
    discrete: Boolean;
    eps_d, u: Double;
    delta, d: Double;
    nsite, n_up, n_dn: LongInt;
    h: array[1..MAX_BATH, 1..MAX_BATH] of Double;
    eps: array[1..MAX_BATH] of Double;
  end;

  TRoots = array[1..MAX_ROOT] of Double;
  TBound = array[1..4] of Double;

procedure ClearProblem(out p: THFProblem);
procedure GaussLegendre(n: LongInt; out t, w: TVec);
function Occupation(e, delta, d: Double): Double;
function OccupationSlope(e, delta, d: Double): Double;
function CriticalU(delta, d: Double): Double;
procedure DiscreteLevels(const p: THFProblem; e_d: Double; nel: LongInt; out nd, esum: Double);
function Occ(const p: THFProblem; e: Double; spin: LongInt): Double;
procedure ScfRoots(const p: THFProblem; out x: TRoots; out nroot: LongInt; out ok: Boolean);
function HFEnergy(const p: THFProblem; n_dn: Double): Double;
procedure BoundStateUpper(e, delta, d: Double; out s, z: Double; out ok: Boolean);
procedure BoundStates(e, delta, d: Double; out b: TBound; out ok: Boolean);
function SpectralDensity(w, e, delta, d: Double): Double;

implementation

const
  PI_ = 3.141592653589793238462643383279502884;

var
  qt, qw: TVec;
  haveNodes: Boolean = False;

procedure ClearProblem(out p: THFProblem);
var
  i, j: LongInt;
begin
  p.discrete := False;
  p.eps_d := 0.0; p.u := 0.0; p.delta := 0.0; p.d := 0.0;
  p.nsite := 0; p.n_up := 0; p.n_dn := 0;
  for i := 1 to MAX_BATH do
  begin
    p.eps[i] := 0.0;
    for j := 1 to MAX_BATH do p.h[i, j] := 0.0;
  end;
end;

{ -- quadrature ------------------------------------------------------------------- }

{ Gauss-Legendre nodes t[1..n] and weights w[1..n] of the n-point rule on (0, 1).

  Reference: Press, Flannery, Teukolsky & Vetterling (1986), Numerical Recipes, S4.5,
             routine GAULEG: Newton's method on P_n from the starting value
             cos(pi (i - 1/4)/(n + 1/2)), P_n and P_n' by the three-term recurrence,
             weight 2/((1 - z^2) P_n'(z)^2) on (-1, 1).
  Convention: nodes ascending; the Newton loop stops when the step is below 1e-15 or
             after 100 steps; the rule is mapped from (-1, 1) to (0, 1).
  Complexity: O(n^2). }
procedure GaussLegendre(n: LongInt; out t, w: TVec);
var
  i, it, m: LongInt;
  z, z1, p1, p2, p3, pp: Double;

  procedure Legendre;
  var
    j: LongInt;
  begin
    p1 := 1.0;
    p2 := 0.0;
    for j := 1 to n do
    begin
      p3 := p2;
      p2 := p1;
      p1 := ((2 * j - 1) * z * p2 - (j - 1) * p3) / j;
    end;
    pp := n * (z * p1 - p2) / (z * z - 1.0);
  end;

begin
  t := nil; w := nil;
  SetLength(t, n + 1);
  SetLength(w, n + 1);
  m := (n + 1) div 2;
  for i := 1 to m do
  begin
    z := Cos(PI_ * (i - 0.25) / (n + 0.5));
    for it := 1 to 100 do
    begin
      Legendre;
      z1 := z;
      z := z1 - p1 / pp;
      if Abs(z - z1) <= 1.0e-15 then break;
    end;
    Legendre;                    { P_n' at the converged node }
    t[i] := 0.5 - 0.5 * z;
    t[n + 1 - i] := 0.5 + 0.5 * z;
    w[i] := 1.0 / ((1.0 - z * z) * pp * pp);
    w[n + 1 - i] := w[i];
  end;
end;

procedure EnsureNodes;
begin
  if not haveNodes then
  begin
    GaussLegendre(NQ, qt, qw);
    haveNodes := True;
  end;
end;

{ |Im Gamma(i nu)|: Delta (wide band), (2 Delta/pi) atan(D/nu) (flat band) }
function GNu(nu, delta, d: Double): Double;
begin
  if d = 0.0 then GNu := delta
  else GNu := (2.0 * delta / PI_) * ArcTan(d / nu);
end;

{ F(E): occupation of one spin of a level at E, continuum bath (HF-L1-4) }
function Occupation(e, delta, d: Double): Double;
var
  c, nu, a, s: Double;
  k: LongInt;
begin
  if e = 0.0 then
  begin
    Occupation := 0.5;
    Exit;
  end;
  EnsureNodes;
  c := Sqrt(delta * delta + e * e);
  s := 0.0;
  for k := 1 to NQ do
  begin
    nu := c * qt[k] / (1.0 - qt[k]);
    a := nu + GNu(nu, delta, d);
    s := s + qw[k] * c / Sqr(1.0 - qt[k]) / (a * a + e * e);
  end;
  Occupation := 0.5 - (e / PI_) * s;
end;

{ F'(E) = -(1/pi) int dnu (a^2 - E^2)/(a^2 + E^2)^2, a = nu + g(nu) }
function OccupationSlope(e, delta, d: Double): Double;
var
  c, nu, a2, s: Double;
  k: LongInt;
begin
  EnsureNodes;
  c := Sqrt(delta * delta + e * e);
  s := 0.0;
  for k := 1 to NQ do
  begin
    nu := c * qt[k] / (1.0 - qt[k]);
    a2 := Sqr(nu + GNu(nu, delta, d));
    s := s + qw[k] * c / Sqr(1.0 - qt[k]) * (a2 - e * e) / Sqr(a2 + e * e);
  end;
  OccupationSlope := -s / PI_;
end;

{ U_c = 1/|F'(0)|: the symmetric-point instability of the non-magnetic solution (HF-L1-7) }
function CriticalU(delta, d: Double): Double;
begin
  CriticalU := -1.0 / OccupationSlope(0.0, delta, d);
end;

{ -- discrete bath -------------------------------------------------------------- }

{ Occupation of the impurity and the sum of the nel lowest levels of the single-particle
  matrix of the discrete bath with the impurity level at e_d (HF-L1-8). }
procedure DiscreteLevels(const p: THFProblem; e_d: Double; nel: LongInt; out nd, esum: Double);
var
  a, v: TMat;
  lam: TVec;
  i, j, k, nsweep: LongInt;
begin
  a := nil;
  SetLength(a, p.nsite + 1, p.nsite + 1);
  for i := 1 to p.nsite do
    for j := 1 to p.nsite do a[i][j] := p.h[i, j];
  for i := 1 to p.nsite do a[i][i] := p.eps[i];
  a[1][1] := e_d;
  JacobiEigen(a, p.nsite, lam, v, nsweep);
  nd := 0.0;
  esum := 0.0;
  for k := 1 to nel do
  begin
    nd := nd + Sqr(v[1][k]);
    esum := esum + lam[k];
  end;
end;

{ Occupation of spin `spin` (0 up, 1 down) for impurity level e }
function Occ(const p: THFProblem; e: Double; spin: LongInt): Double;
var
  nd, esum: Double;
  nel: LongInt;
begin
  if p.discrete then
  begin
    if spin = 0 then nel := p.n_up else nel := p.n_dn;
    DiscreteLevels(p, e, nel, nd, esum);
    Occ := nd;
  end
  else
    Occ := Occupation(e, p.delta, p.d);
end;

{ g(x) = n_dn(eps_d + U n_up(eps_d + U x)) - x }
function GFun(const p: THFProblem; x: Double): Double;
begin
  GFun := Occ(p, p.eps_d + p.u * Occ(p, p.eps_d + p.u * x, 0), 1) - x;
end;

{ -- self-consistency ------------------------------------------------------------ }

{ All roots x = n_down of g on [0, 1], ascending: sign changes on the scan grid
  x_j = j/NSCAN, each refined by bisection to adjacent doubles; an exact zero at an end
  is a root, an exact zero inside sets ok = False.

  Reference: bisection, Press et al. (1986), S9.1 (routine RTBIS), with the stopping rule
             "the midpoint equals an end point" instead of an absolute accuracy.
  Complexity: NSCAN + NBISECT * nroot evaluations of g. }
procedure ScfRoots(const p: THFProblem; out x: TRoots; out nroot: LongInt; out ok: Boolean);
var
  xs, gs: array[0..NSCAN] of Double;
  j: LongInt;

  procedure Push(v: Double);
  begin
    if nroot >= MAX_ROOT then
    begin
      ok := False;
      Exit;
    end;
    nroot := nroot + 1;
    x[nroot] := v;
  end;

  function BisectX(a, b, fa: Double): Double;
  var
    m, fm: Double;
    it: LongInt;
  begin
    for it := 1 to NBISECT do
    begin
      m := 0.5 * (a + b);
      if (m <= a) or (m >= b) then break;
      fm := GFun(p, m);
      if (fm < 0.0) = (fa < 0.0) then
      begin
        a := m;
        fa := fm;
      end
      else
        b := m;
    end;
    BisectX := 0.5 * (a + b);
  end;

begin
  ok := True;
  nroot := 0;
  for j := 1 to MAX_ROOT do x[j] := 0.0;
  for j := 0 to NSCAN do
  begin
    xs[j] := j / NSCAN;
    gs[j] := GFun(p, xs[j]);
  end;
  if Abs(gs[0]) <= END_TOL then
  begin
    Push(0.0);
    gs[0] := 1.0;
  end;
  for j := 0 to NSCAN - 1 do
  begin
    if (j + 1 = NSCAN) and (Abs(gs[j + 1]) <= END_TOL) then
    begin
      Push(1.0);
      break;
    end;
    if gs[j + 1] = 0.0 then
    begin
      ok := False;
      Exit;
    end;
    if (gs[j] < 0.0) <> (gs[j + 1] < 0.0) then Push(BisectX(xs[j], xs[j + 1], gs[j]));
  end;
end;

{ Hartree-Fock energy of a discrete-bath solution: the occupied levels of both spins minus
  the double counting U n_u n_d (HF-L1-8) }
function HFEnergy(const p: THFProblem; n_dn: Double): Double;
var
  n_up, eu, nd2, ed: Double;
begin
  DiscreteLevels(p, p.eps_d + p.u * n_dn, p.n_up, n_up, eu);
  DiscreteLevels(p, p.eps_d + p.u * n_up, p.n_dn, nd2, ed);
  HFEnergy := eu + ed - p.u * n_up * n_dn;
end;

{ -- flat band: split-off states and spectral density (HF-L1-6) ------------------- }

function UpperF(s, e, delta, d: Double): Double;
begin
  UpperF := (d + s) - e - (delta / PI_) * Ln((2.0 * d + s) / s);
end;

{ Split-off state above the band at omega = D + s, weight z; ok = False if it lies closer
  to the edge than the search resolves. }
procedure BoundStateUpper(e, delta, d: Double; out s, z: Double; out ok: Boolean);
var
  a, b, fa, m, fm: Double;
  it: LongInt;
begin
  a := Ln(S_MIN * d);
  b := Ln(d + Abs(e) + 2.0 * delta);
  fa := UpperF(Exp(a), e, delta, d);
  ok := fa < 0.0;
  s := 0.0;
  z := 0.0;
  if not ok then Exit;
  for it := 1 to NBISECT do
  begin
    m := 0.5 * (a + b);
    if (m <= a) or (m >= b) then break;
    fm := UpperF(Exp(m), e, delta, d);
    if (fm < 0.0) = (fa < 0.0) then
    begin
      a := m;
      fa := fm;
    end
    else
      b := m;
  end;
  s := Exp(0.5 * (a + b));
  z := 1.0 / (1.0 + (delta / PI_) * 2.0 * d / (s * (2.0 * d + s)));
end;

{ (s_low, Z_low, s_high, Z_high): states at -D - s_low and D + s_high }
procedure BoundStates(e, delta, d: Double; out b: TBound; out ok: Boolean);
var
  ok1, ok2: Boolean;
begin
  BoundStateUpper(-e, delta, d, b[1], b[2], ok1);
  BoundStateUpper(e, delta, d, b[3], b[4], ok2);
  ok := ok1 and ok2;
end;

{ rho(omega) = (1/pi) Delta / ((omega - E - Lambda(omega))^2 + Delta^2), |omega| < D;
  Lambda = (Delta/pi) ln((D + omega)/(D - omega)), zero for the wide band }
function SpectralDensity(w, e, delta, d: Double): Double;
var
  x: Double;
begin
  x := w - e;
  if d <> 0.0 then x := x - (delta / PI_) * Ln((d + w) / (d - w));
  SpectralDensity := delta / (PI_ * (x * x + delta * delta));
end;

end.
