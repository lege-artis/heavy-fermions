{ hf_kondo.pas -- heavy-fermions reference, level L2: the Schrieffer-Wolff exchange, poor man's
  scaling of the Kondo coupling and the Kondo temperature, Pascal.

  The canonical numbers are those of the Python oracle shared/physics/hf_kondo.py; this unit
  reproduces them with its own arithmetic, line for line with the Fortran module
  backends/fortran/src/hf_kondo.f90: the closed forms, classical RK4 for the flow, the
  scaling length by Gauss-Legendre (nodes of unit hf_mf), and the two-site splitting by the
  Jacobi solver of level L0 (unit hf_ed).

  Conventions (shared/canonical-equations/hf-l2-kondo-scaling.md, HF-L2-1 .. 7):
    * H_K = J S . s_0, s_0 = (1/2) c+ sigma c; two spins coupled by J split by exactly J;
    * Schrieffer-Wolff:  J = 2 V^2 (1/(-eps_d) + 1/(eps_d + U)),  -U < eps_d < 0   (HF-L2-1)
    * g = rho0 J, l = ln(D0/D);  dg/dl = g^2 (one loop),  g^2 - g^3/2 (two loops)  (HF-L2-3, 5)
    * T_K = D exp(-1/g) (one loop),  D exp(-1/g) sqrt(g/(2 - g)) (two loops)      (HF-L2-4, 6)
    * symmetric Anderson point, flat band of half-width D: g = 8 Delta/(pi U)        (HF-L2-7)

  Routines implementing a textbook method (doctrine C3):
    FlowRK4        classical fourth-order Runge-Kutta, NRK equal steps from l = 0.
                   Press, Flannery, Teukolsky, Vetterling, Numerical Recipes (1986), s. 15.1,
                   eq. 15.1.3 (RK4); O(NRK).
    ScalingLength  Gauss-Legendre quadrature in s = ln g of l = int g/beta(g) ds,
                   nodes from GaussLegendre (Numerical Recipes 1986, s. 4.5); O(NQ).

  License: Apache-2.0. ASCII-only source. }

unit hf_kondo;

{$mode objfpc}{$H+}

interface

uses
  hf_ed, hf_mf;

const
  NRK = 2000;

function SwExchange(eps_d, u, v: Double): Double;
function TwoSiteSplitting(eps_d, u, v: Double; out ndim: LongInt): Double;
function Beta(g: Double; loops: LongInt): Double;
function FlowRK4(g0, l: Double; loops: LongInt): Double;
function ScalingLength(g0, g1: Double; loops: LongInt): Double;
function KondoTemperature(d, g: Double; loops: LongInt): Double;
function AndersonCoupling(u, delta, d: Double): Double;

implementation

const
  PI_ = 3.141592653589793238462643383279502884;

var
  qt, qw: TVec;
  haveNodes: Boolean = False;

{ HF-L2-1. The caller keeps -U < eps_d < 0. }
function SwExchange(eps_d, u, v: Double): Double;
begin
  Result := 2.0 * v * v * (1.0 / (-eps_d) + 1.0 / (eps_d + u));
end;

{ HF-L2-2. E_triplet - E_singlet of the two-site Anderson model with two electrons (L0). }
function TwoSiteSplitting(eps_d, u, v: Double; out ndim: LongInt): Double;
var
  m: THFModel;
  st, ss: THFSector;
begin
  ClearModel(m);
  m.nsite := 2;
  m.h[1, 2] := v;
  m.h[2, 1] := v;
  m.eps[1] := eps_d;
  m.u[1] := u;
  Diagonalise(m, 2, 2, st);
  Diagonalise(m, 2, 0, ss);
  ndim := ss.ndim;
  Result := st.energies[1] - ss.energies[1];
end;

function Beta(g: Double; loops: LongInt): Double;
begin
  if loops = 1 then Result := g * g
  else Result := g * g - 0.5 * g * g * g;
end;

function FlowRK4(g0, l: Double; loops: LongInt): Double;
var
  g, h, k1, k2, k3, k4: Double;
  i: LongInt;
begin
  h := l / NRK;
  g := g0;
  for i := 1 to NRK do
  begin
    k1 := Beta(g, loops);
    k2 := Beta(g + 0.5 * h * k1, loops);
    k3 := Beta(g + 0.5 * h * k2, loops);
    k4 := Beta(g + h * k3, loops);
    g := g + h * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0;
  end;
  Result := g;
end;

function ScalingLength(g0, g1: Double; loops: LongInt): Double;
var
  s0, s1, g, acc: Double;
  k: LongInt;
begin
  if not haveNodes then
  begin
    GaussLegendre(NQ, qt, qw);
    haveNodes := True;
  end;
  s0 := Ln(g0);
  s1 := Ln(g1);
  acc := 0.0;
  for k := 1 to NQ do
  begin
    g := Exp(s0 + (s1 - s0) * qt[k]);
    acc := acc + qw[k] * g / Beta(g, loops);
  end;
  Result := (s1 - s0) * acc;
end;

function KondoTemperature(d, g: Double; loops: LongInt): Double;
begin
  Result := d * Exp(-1.0 / g);
  if loops = 2 then Result := Result * Sqrt(g / (2.0 - g));
end;

{ HF-L2-7: rho0 = 1/(2D), V^2 = Delta/(pi rho0), g = rho0 8 V^2/U. }
function AndersonCoupling(u, delta, d: Double): Double;
var
  rho0, v2: Double;
begin
  rho0 := 1.0 / (2.0 * d);
  v2 := delta / (PI_ * rho0);
  Result := rho0 * 8.0 * v2 / u;
end;

end.
