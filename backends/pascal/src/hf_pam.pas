{ hf_pam.pas -- heavy-fermions reference, level L4: the periodic Anderson model in the slave-boson
  mean field (U = infinity, spin degeneracy N = 2), Pascal.

  The canonical numbers are those of the Python oracle shared/physics/hf_pam.py; this unit
  reproduces them with its own arithmetic, line for line with the Fortran module
  backends/fortran/src/hf_pam.f90: the closed forms in the band energy, the cancellation-free
  distance of the renormalised level above the lower band, and the nested bisection of the saddle
  point (NBIS halvings, stopped when the midpoint is an end point).

  Conventions (shared/canonical-equations/hf-l4-pam.md, HF-L4-1 .. 7):
    * flat conduction band eps in [-D, D], rho = 1/(2D) per spin; local hybridisation V;
    * per k the 2 x 2 problem [[eps, V~], [V~, eps_f~]], V~ = r V, eps_f~ = eps_f + lambda;
      E_+-(eps) = ((eps + eps_f~) +- sqrt((eps - eps_f~)^2 + 4 V~^2)) / 2         (HF-L4-2)
    * Luttinger: mu = E_-(eps*), eps* = D (n - 1); T* = eps_f~ - mu               (HF-L4-3)
    * n_f = 2 rho V~^2 (1/T* - 1/(eps_f~ - E_lo)), E_lo = E_-(-D);
      <c+f + f+c> = 4 rho V~ ln(T*/(eps_f~ - E_lo))                               (HF-L4-4)
    * saddle point at fixed n: n_f + r^2 = 1 and
      eps_f~ - eps_f = 2 rho V^2 ln((eps_f~ - E_lo)/T*)                            (HF-L4-5)
    * m*/m = 1 + V~^2/T*^2; gaps 2 V~ (direct) and E_+(-D) - E_-(D) (indirect)    (HF-L4-6)

  Routines implementing a textbook method (doctrine C3):
    PamSolve   bisection (sign test on the left end point), nested: eps_f~ for given r inside,
               r on [1e-8, 1] outside; Press, Flannery, Teukolsky, Vetterling, Numerical
               Recipes (1986), s. 9.1. O(NBIS^2) evaluations of closed forms.

  License: Apache-2.0. ASCII-only source. }

unit hf_pam;

{$mode objfpc}{$H+}

interface

const
  NBIS = 200;

function PamAbove(ef, vt, eps: Double): Double;
function PamTstar(ef, vt, n, d: Double): Double;
procedure PamOccupations(ts, ef, vt, d: Double; out nf, cf: Double);
procedure PamSolve(eps_f, v, n, d: Double; out r, ef, mu, lam, nf, nc, vt, ts: Double);
function PamMassRatio(ts, vt: Double): Double;
procedure PamGaps(ef, vt, d: Double; out direct, indirect: Double);

implementation

{ eps_f~ - E_-(eps) > 0 without cancellation. }
function PamAbove(ef, vt, eps: Double): Double;
var
  a, root: Double;
begin
  a := ef - eps;
  root := Sqrt(a * a + 4.0 * vt * vt);
  if a >= 0.0 then
    Result := 0.5 * (a + root)
  else
    Result := 2.0 * vt * vt / (root - a);
end;

{ HF-L4-3. T* = eps_f~ - mu for n electrons per site. }
function PamTstar(ef, vt, n, d: Double): Double;
begin
  Result := PamAbove(ef, vt, d * (n - 1.0));
end;

{ HF-L4-4. n_f and <c+f + f+c> per site from T*. }
procedure PamOccupations(ts, ef, vt, d: Double; out nf, cf: Double);
var
  rho, top: Double;
begin
  rho := 0.5 / d;
  top := PamAbove(ef, vt, -d);
  nf := 2.0 * rho * vt * vt * (1.0 / ts - 1.0 / top);
  cf := 4.0 * rho * vt * Ln(ts / top);
end;

{ The lambda equation as a function of eps_f~ (HF-L4-5). }
function GEf(ef, eps_f, v, vt, n, d: Double): Double;
var
  rho: Double;
begin
  rho := 0.5 / d;
  Result := ef - eps_f - 2.0 * rho * v * v * Ln(PamAbove(ef, vt, -d) / PamTstar(ef, vt, n, d));
end;

{ The renormalised level for a given r: bracket widened around eps* until it holds, then bisected. }
function EfOfR(r, eps_f, v, n, d: Double): Double;
var
  vt, lo, hi, step, a, b, m, fa, fm: Double;
  it: LongInt;
begin
  vt := r * v;
  lo := d * (n - 1.0) - d;
  hi := d * (n - 1.0) + d;
  step := d;
  while GEf(lo, eps_f, v, vt, n, d) > 0.0 do
  begin
    lo := lo - step;
    step := step * 2.0;
  end;
  step := d;
  while GEf(hi, eps_f, v, vt, n, d) < 0.0 do
  begin
    hi := hi + step;
    step := step * 2.0;
  end;
  a := lo;
  b := hi;
  fa := GEf(a, eps_f, v, vt, n, d);
  for it := 1 to NBIS do
  begin
    m := 0.5 * (a + b);
    if (m = a) or (m = b) then Break;
    fm := GEf(m, eps_f, v, vt, n, d);
    if (fm > 0.0) = (fa > 0.0) then
    begin
      a := m;
      fa := fm;
    end
    else
      b := m;
  end;
  Result := 0.5 * (a + b);
end;

{ The constraint as a function of r: n_f(r) + r^2 - 1. }
function HR(r, eps_f, v, n, d: Double): Double;
var
  ef, vt, nf, cf: Double;
begin
  ef := EfOfR(r, eps_f, v, n, d);
  vt := r * v;
  PamOccupations(PamTstar(ef, vt, n, d), ef, vt, d, nf, cf);
  Result := nf + r * r - 1.0;
end;

{ The saddle point at fixed n (HF-L4-5): r, eps_f~, mu, lambda, n_f, n_c, V~, and T* = eps_f~ - mu
  computed directly (ef - mu would lose |mu|/T* ulps in the Kondo limit). }
procedure PamSolve(eps_f, v, n, d: Double; out r, ef, mu, lam, nf, nc, vt, ts: Double);
var
  a, b, m, fa, fm, cf: Double;
  it: LongInt;
begin
  a := 1.0e-8;
  b := 1.0;
  fa := HR(a, eps_f, v, n, d);
  for it := 1 to NBIS do
  begin
    m := 0.5 * (a + b);
    if (m = a) or (m = b) then Break;
    fm := HR(m, eps_f, v, n, d);
    if (fm > 0.0) = (fa > 0.0) then
    begin
      a := m;
      fa := fm;
    end
    else
      b := m;
  end;
  r := 0.5 * (a + b);
  ef := EfOfR(r, eps_f, v, n, d);
  vt := r * v;
  PamOccupations(PamTstar(ef, vt, n, d), ef, vt, d, nf, cf);
  ts := PamTstar(ef, vt, n, d);
  mu := ef - ts;
  lam := ef - eps_f;
  nc := n - nf;
end;

{ HF-L4-6, from T*. }
function PamMassRatio(ts, vt: Double): Double;
begin
  Result := 1.0 + vt * vt / (ts * ts);
end;

{ HF-L4-2. Direct gap 2 V~ and indirect gap E_+(-D) - E_-(D), as the sum of two positive distances
  (E_+(-D) - eps_f~) + (eps_f~ - E_-(D)); the difference of the band edges would cancel. }
procedure PamGaps(ef, vt, d: Double; out direct, indirect: Double);
begin
  direct := 2.0 * vt;
  indirect := PamAbove(-d, vt, ef) + PamAbove(ef, vt, d);
end;

end.
