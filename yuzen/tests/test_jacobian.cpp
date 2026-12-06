/**************************************************************************
*  Yuzen - thin liquid film flow solver (lubrication approximation)
*
*  test_jacobian.cpp : each term's Jacobian against a finite difference of
*                      the term itself
*
*  The Newton iteration of the film-height equation solves with
*
*      J(h) = d/dh [ A(h) h ],
*
*  assembled as A(h) (SetMatrixA) plus what each term adds for the
*  dependence of its coefficients on h (SetJacobiMatrix). A mistake in that
*  second part does not change what the iteration converges to, only how
*  fast, so none of the solver tests can see it: they converge anyway, a
*  little slower. It shows up instead as a time step that collapses on a
*  hard case. Here the product J(h) v is compared with the central
*  difference [R(h + e v) - R(h - e v)] / 2e of R(h) = A(h) h, term by
*  term, in 1-D and 2-D, on a film that is not flat, over a substrate that is
*  not flat, with a concentration that varies -- so that every coefficient
*  of every term depends on position.
*
*  The kind of error it catches: the derivative of the face mobility taken
*  at the neighbor for the center column too (vertical gravity, disjoining
*  pressure); all of Pi' added to a Jacobian that already holds Pi/h from A
*  (disjoining pressure); a factor h missing from the sideways outflow of
*  the 1-D centrifugal term.
*
*  Copyright 2017-2026 Suguru Shiratori, Tokyo City University
*  SPDX-License-Identifier: Apache-2.0
**************************************************************************/

#include "doctest/doctest.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "NonDimensionalNumbers.h"
#include "LubFields.h"
#include "BoundaryCondition.h"
#include "CRS_Matrix.h"
#include "WellMixedTraits.h"
#include "RheologyKernel.h"
#include <type_traits>
#include "FiniteDifferences.h"

using namespace yuzen;
using namespace yuzen::grid;

namespace {

const double PI = 3.14159265358979323846;

enum Term { tLaplace, tVertical, tParallel, tCentrifugal, tSoluto, tDisjoining, tCoriolis, tCross, tCorPar, tAll };

const char *Name(Term t)
{
	switch(t)
	{
	case tLaplace:     return "capillary pressure";
	case tVertical:    return "vertical gravity";
	case tParallel:    return "in-plane gravity";
	case tCentrifugal: return "centrifugal";
	case tSoluto:      return "Marangoni";
	case tCoriolis:    return "centrifugal and Euler across G (Coriolis)";
	case tCorPar:      return "in-plane gravity across g (Coriolis)";
	case tAll:         return "every term";
	case tCross:       return "potential terms and Marangoni across the gradient (Coriolis)";
	default:           return "disjoining pressure";
	}
}

//  The Navier slip length [m] MakeInput gives (Physics.Slip); 0: none. Set
//  by the slip test cases through SlipScope, for the duration of one case.
double gSlipLength = 0.0;
struct SlipScope
{
	explicit SlipScope(double len) { gSlipLength = len; }
	~SlipScope() { gSlipLength = 0.0; }
};

//  The frozen arm [m] MakeInput gives the centrifugal term
//  (Physics.Centrifugal.Arm, along 0.6 rad in 2-D); 0: the arm from the
//  axis. Set through ArmScope, for the duration of one case.
double gArm = 0.0;
//  The Coriolis mobility (Physics.Centrifugal.Coriolis) with a rate
//  schedule, set through CoriolisScope for one case: water-like viscosity
//  and rates of 5e3 -> 1e4 rad/s over 1 ms (times sign), so that E = h0/delta
//  is 0.7 at t = 0 and x = h/delta runs from 0.2 to 2, across the switch
//  of CoriolisProfile.h from the series to the closed form at 0.5.
double gCoriolis = 0.0;		// 0: off; otherwise the sign of the rate
struct CoriolisScope
{
	explicit CoriolisScope(double sign) { gCoriolis = sign; }
	~CoriolisScope() { gCoriolis = 0.0; }
};
//  A generalized Newtonian viscosity ([Fluid.Rheology]) for one case:
//  the model and its parameters, set through RheoScope
std::string gRheo = "Newtonian";
double gRheoA = 0, gRheoB = 0, gRheoC = 0;
struct RheoScope
{
	RheoScope(const char *m, double a, double b, double c) { gRheo = m; gRheoA = a; gRheoB = b; gRheoC = c; }
	~RheoScope() { gRheo = "Newtonian"; }
};
//  The full curvature (Physics.LaplacePressure.Curvature = "full") for one
//  case, on a grid shrunk by the factor given, so that the film's slopes
//  are of order 1 and the face weights 1/sqrt(1 + |grad f|^2) of
//  Curvature.h run from about 0.4 to 1
bool gFullCurv = false;
double gShrink = 1.0;
struct FullCurvScope
{
	explicit FullCurvScope(double shrink) { gFullCurv = true; gShrink = shrink; }
	~FullCurvScope() { gFullCurv = false; gShrink = 1.0; }
};
struct ArmScope
{
	explicit ArmScope(double r0) { gArm = r0; }
	~ArmScope() { gArm = 0.0; }
};

//  One term on; the fluid properties depend on the concentration.
Input MakeInput(Term t)
{
	Input inp;
	//  Input() leaves the flags unset (the parser sets every one), and a
	//  copy of an indeterminate bool is undefined (UBSan stops on it):
	//  clear those this test does not set itself.
	inp.Physics.ConcField.EnableConvection = inp.Physics.ConcField.EnableDiffusion = false;
	inp.Physics.Source.Enable = false;
	inp.Output.Overwrite = inp.Output.Dimensioned = false;
	inp.Output.FieldData.NeutralFile = inp.Output.FieldData.VTKFile = false;
	inp.Numerics.TimeStepControl.Enable = false;
	inp.Numerics.HeightEquation.LinearSolver.RowScaling = false;
	inp.Numerics.ConcEquation.LinearSolver.RowScaling = false;
	inp.Numerics.ManufacturedSolution.Enable = false;
	inp.Restart.Enable = inp.Restart.ASCII = false;
	inp.LengthScaleType = "capillary";
	inp.LengthScale     = 0;

	inp.Fluid.Density.Value            = 1000.0;
	inp.Fluid.SurfaceTension.BaseValue = 30.0e-3;
	inp.Fluid.SurfaceTension.BaseConc  = 0.5;
	inp.Fluid.SurfaceTension.Coef      = 10.0e-3;
	inp.Fluid.Viscosity.BaseValue      = 100.0e-3;
	inp.Fluid.Viscosity.BaseConc       = 0.5;
	inp.Fluid.Viscosity.Exponent       = 3.0;
	inp.Fluid.Diffusivity.BaseValue    = 1.0e-9;
	inp.Fluid.Diffusivity.BaseConc     = 0.5;
	inp.Fluid.Diffusivity.Exponent     = 0.0;
	inp.Fluid.MolarMass.Solvent        = 100.0;
	inp.Fluid.MolarMass.Resin          = 2000.0;

	inp.Initial.SurfaceShape.TotalHeight    = 10e-6;
	inp.Initial.SurfaceShape.PrecursorRatio = 0.1;

	inp.Physics.ConcField.Model            = "WM";
	inp.Physics.LaplacePressure.Enable     = (t == tLaplace || t == tCross || t == tAll);
	inp.Physics.LaplacePressure.Curvature  = gFullCurv ? "full" : "linear";
	inp.Physics.SolutoCapillarity.Enable   = (t == tSoluto || t == tCross || t == tAll);
	inp.Physics.VerticalGravity.Enable     = (t == tVertical || t == tCross || t == tAll);
	inp.Physics.VerticalGravity.Acceleration     = 9.80665;
	inp.Physics.HorizontalGravity.Enable   = (t == tParallel || t == tCorPar || t == tAll);
	inp.Physics.HorizontalGravity.Acceleration.assign(2, 0.0);
	inp.Physics.HorizontalGravity.Acceleration[0] = 4.903;
	inp.Physics.HorizontalGravity.Acceleration[1] = -2.0;
	inp.Physics.Centrifugal.Enable         = (t == tCentrifugal || t == tAll);
	inp.Physics.Centrifugal.RotationRate   = 40.0;
	inp.Physics.Centrifugal.RotationAxis.assign(2, 0.0);
	inp.Physics.Centrifugal.RotationAxis[0] = 0.13e-3;
	inp.Physics.Centrifugal.RotationAxis[1] = -0.07e-3;
	inp.Physics.Centrifugal.ArmSet          = gArm > 0;
	inp.Physics.Centrifugal.Arm             = gArm;
	inp.Physics.Centrifugal.ArmDirection    = 0.6;
	inp.Physics.Evaporation.Enable         = false;
	inp.Physics.Evaporation.Coef           = 0.0;
	inp.Physics.DisjoiningPressure.Enable       = (t == tDisjoining || t == tCross || t == tAll);
	inp.Physics.DisjoiningPressure.ContactAngle = 10.0;
	inp.Physics.DisjoiningPressure.ExponentN    = 3.0;
	inp.Physics.DisjoiningPressure.ExponentM    = 2.0;
	inp.Physics.Slip.Enable = gSlipLength > 0;
	inp.Physics.Slip.Length = gSlipLength;
	inp.Fluid.Rheology.Model = gRheo;
	if(gRheo == "Ellis")   { inp.Fluid.Rheology.HalfStress = gRheoA; inp.Fluid.Rheology.Alpha = gRheoB; }
	if(gRheo == "Carreau") { inp.Fluid.Rheology.TimeConstant = gRheoA; inp.Fluid.Rheology.PowerIndex = gRheoB;
	                         inp.Fluid.Rheology.InfiniteViscosity = gRheoC; }
	inp.Physics.Centrifugal.Coriolis = (gCoriolis != 0);
	inp.Physics.Centrifugal.Schedule.Present = false;
	if(gCoriolis != 0)
	{
		//  The frame rotates for every term (the Coriolis factors need it);
		//  each kernel is tested on its own, so only its own term counts
		inp.Physics.Centrifugal.Enable = true;
		inp.Fluid.Viscosity.BaseValue = 1.0e-3;
		inp.Physics.Centrifugal.RotationRate = 1.0e4;
		inp.Physics.Centrifugal.Schedule.Present = true;
		inp.Physics.Centrifugal.Schedule.Times = {0.0, 1.0e-3};
		inp.Physics.Centrifugal.Schedule.Rates = {gCoriolis * 5.0e3, gCoriolis * 1.0e4};
	}
	return inp;
}

Input::I_Grid MakeGrid(bool twoD, int nx, int ny, double scale)
{
	Input::I_Grid g;
	g.Dimension = twoD ? "xyh" : "xh";
	g.Xmin = -0.5e-3 / scale / gShrink; g.Xmax = 0.5e-3 / scale / gShrink;
	g.Ymin = -0.4e-3 / scale / gShrink; g.Ymax = 0.4e-3 / scale / gShrink;
	if(!twoD) { g.Ymin = -1.0; g.Ymax = 1.0; }
	g.Nx = nx; g.Ny = twoD ? ny : 1; g.Nz = 1;
	return g;
}

Input::I_Substrate FlatSubstrate()
{
	Input::I_Substrate s;
	s.TotalHeight = 0.0;
	return s;
}

//  Smooth fields over the whole grid, ghosts included. x and y are
//  dimensionless; X and Y are the half-widths of the domain.
struct Shapes
{
	double X, Y, hmin;
	//  front: a film rising through a steep front in x and in y instead of
	//  the waves, for the limited schemes. It has no extremum, where the
	//  limiter has a kink at a zero difference (the ramp keeps every
	//  difference above 0.01), and its fronts are steep enough that the
	//  ratio r of successive differences runs from below 0.4 to above 4
	//  through every branch of Koren's limiter, on the grids used here
	//  (28 cells in 1-D, 18 x 14 in 2-D), while no r comes within 0.05 of
	//  a kink (0.4 or 4).
	bool front;
	double H(double x, double y) const
	{
		if(front)
			return hmin + 0.3 * (1.0 + 0.4 * x / X + 0.9 * std::tanh(16.5 * x / X + 0.3))
			                  * (1.0 + 0.4 * y / Y + 0.9 * std::tanh(9.0 * y / Y + 0.3));
		return hmin + 0.6 * (1.0 + std::sin(PI * x / X + 0.3)) * (1.1 + 0.4 * std::cos(PI * y / Y - 0.2));
	}
	double S(double x, double y) const { return 0.3 * std::cos(0.7 * PI * x / X) * std::sin(0.5 * PI * y / Y + 0.4); }
	double C(double x, double y) const { return 0.5 + 0.15 * std::sin(0.8 * PI * x / X - 0.5) + 0.1 * std::cos(0.6 * PI * y / Y); }
	//  The direction of the perturbation: anything that is not smooth
	double V(int k) const { return std::sin(12.9898 * k + 78.233) * 0.5 + std::cos(3.1 * k * k); }
};

//------------------------------------------------------------------
//  The comparison, for one term. Grid, field and term are those of the
//  1-D or the 2-D model (the traits Tr); returns the largest error of
//  J v against the central difference, relative to the largest entry of
//  the central difference, over the rows of the interior.
//------------------------------------------------------------------
template<class Tr, class FieldT, class TermT>
double JacobianError(TermT &term, FieldT &field, const Shapes &sh, double eps)
{
	typedef typename Tr::Grid Grid;
	typedef typename Tr::Site Site;
	Grid *G = field.GetGridPtr();

	int n = 0;
	for(Site s = G->template First<Site>(); s != G->template Last<Site>(); ++s)
		n = std::max(n, Tr::Index(G, s) + 1);

	std::vector<double> h0(n, 0.0), v(n, 0.0);
	std::vector<char> inside(n, 0);
	for(Site s = G->template First<Site>(); s != G->template Last<Site>(); ++s)
	{
		double x, y;
		Tr::SiteXY(G, s, x, y);
		const int i = Tr::Index(G, s);
		h0[i] = sh.H(x, y);
		field.HH(s) = h0[i];
		field.SS(s) = sh.S(x, y);
		field.CC(s) = sh.C(x, y);
		inside[i] = (G->CheckGhost(s) == Grid::Inside);
		if(inside[i]) v[i] = sh.V(i);
	}

	auto setH = [&](double e)
	{
		for(Site s = G->template First<Site>(); s != G->template Last<Site>(); ++s)
		{
			const int i = Tr::Index(G, s);
			field.HH(s) = h0[i] + e * v[i];
		}
	};
	auto assembleA = [&](CRS_Matrix &A)
	{
		A.Build(n);
		for(int i = 0; i < n; ++i) { A(i, i) = 0.0; if(!inside[i]) A.SetAsBC(i); }
		term.SetMatrixA(A, field);
	};
	auto residual = [&](double e, Vector<double> &R)
	{
		setH(e);
		CRS_Matrix A;
		assembleA(A);
		Vector<double> h(n);
		for(int i = 0; i < n; ++i) h[i] = h0[i] + e * v[i];
		R.resize(n);
		A.MatVec(R, h);
	};

	setH(0.0);
	CRS_Matrix J;
	assembleA(J);
	term.SetJacobiMatrix(J, field);
	Vector<double> vv(n), Jv(n);
	for(int i = 0; i < n; ++i) vv[i] = v[i];
	J.MatVec(Jv, vv);

	Vector<double> Rp(n), Rm(n);
	residual(+eps, Rp);
	residual(-eps, Rm);
	setH(0.0);

	double worst = 0, scale = 0;
	for(int i = 0; i < n; ++i)
	{
		if(!inside[i]) continue;
		const double fd = (Rp[i] - Rm[i]) / (2.0 * eps);
		scale = std::max(scale, std::fabs(fd));
		worst = std::max(worst, std::fabs(Jv[i] - fd));
	}
	return scale > 0 ? worst / scale : 0.0;
}

//------------------------------------------------------------------
//  What the term puts through the edges: |sum of A(h) h over the interior
//  rows| relative to sum |A(h) h| (the grids are uniform, so the sum is
//  the volume balance up to the cell measure). The ghosts hold the smooth
//  shapes, not what the boundary condition would put there: on a wall the
//  flux of an upwinded term must be zero whatever they hold.
//------------------------------------------------------------------
template<class Tr, class FieldT, class TermT>
double WallLeak(TermT &term, FieldT &field, const Shapes &sh)
{
	typedef typename Tr::Grid Grid;
	typedef typename Tr::Site Site;
	Grid *G = field.GetGridPtr();
	int n = 0;
	for(Site s = G->template First<Site>(); s != G->template Last<Site>(); ++s)
		n = std::max(n, Tr::Index(G, s) + 1);
	std::vector<char> inside(n, 0);
	Vector<double> h(n);
	for(Site s = G->template First<Site>(); s != G->template Last<Site>(); ++s)
	{
		double x, y;
		Tr::SiteXY(G, s, x, y);
		const int i = Tr::Index(G, s);
		h[i] = field.HH(s) = sh.H(x, y);
		field.SS(s) = sh.S(x, y);
		field.CC(s) = sh.C(x, y);
		inside[i] = (G->CheckGhost(s) == Grid::Inside);
	}
	CRS_Matrix A;
	A.Build(n);
	for(int i = 0; i < n; ++i) { A(i, i) = 0.0; if(!inside[i]) A.SetAsBC(i); }
	term.SetMatrixA(A, field);
	Vector<double> R(n);
	A.MatVec(R, h);
	//  The sink on the diagonal that is not a face flux (SideRate: the 1-D
	//  sideways outflow and the spin-off sink of a frozen arm) is taken off:
	//  what is left is the sum of the face fluxes, zero in a closed box.
	for(Site s = G->template First<Site>(); s != G->template Last<Site>(); ++s)
	{
		const int i = Tr::Index(G, s);
		if(inside[i]) R[i] -= term.SideRate(s, field);
	}
	double sum = 0, mag = 0;
	for(int i = 0; i < n; ++i)
		if(inside[i]) { sum += R[i]; mag += std::fabs(R[i]); }
	return mag > 0 ? std::fabs(sum) / mag : 0.0;
}

//------------------------------------------------------------------
//  The conservative form of A h (PhysicsTermBase::AddConservative) of the
//  capillary pressure and the vertical gravity, against the product of
//  their entries of A with h. Returns, over the interior rows,
//    agree: max |A h - AddConservative| / max_i sum_j |A_ij h_j|
//    sum:   |sum of AddConservative| / sum of |AddConservative|
//  With mirror = true the ghosts of h, s and c are the mirror image of the
//  interior (what Symmetry edges give), so the box is closed: every edge
//  face then carries exactly no flux and each interior face's flux is taken
//  out of one cell and put into the other, so sum is at rounding of the
//  fluxes, not of the entries of A times h.
//------------------------------------------------------------------
template<class Tr, class FieldT, class TermT>
void ConservativeForm(TermT &term, FieldT &field, const Shapes &sh, bool mirror,
                      double &agree, double &sum)
{
	typedef typename Tr::Grid Grid;
	typedef typename Tr::Site Site;
	Grid *G = field.GetGridPtr();
	int n = 0;
	for(Site s = G->template First<Site>(); s != G->template Last<Site>(); ++s)
		n = std::max(n, Tr::Index(G, s) + 1);

	//  The rows are ix + nx iy (1-D: ix). The mirror of an index along one
	//  axis: 0 <-> 3, 1 <-> 2 at either end.
	const int nx = G->nx(), ny = n / nx;
	auto mir = [](int i, int nn) { return i < 2 ? 3 - i : (i >= nn - 2 ? 2 * nn - 5 - i : i); };
	std::vector<char> inside(n, 0);
	std::vector<double> hv(n), sv(n), cv(n);
	for(Site s = G->template First<Site>(); s != G->template Last<Site>(); ++s)
	{
		const int i = Tr::Index(G, s);
		inside[i] = (G->CheckGhost(s) == Grid::Inside);
		double x, y;
		Tr::SiteXY(G, s, x, y);
		hv[i] = sh.H(x, y); sv[i] = sh.S(x, y); cv[i] = sh.C(x, y);
	}
	Vector<double> h(n);
	for(Site s = G->template First<Site>(); s != G->template Last<Site>(); ++s)
	{
		const int i = Tr::Index(G, s);
		const int j = mirror ? mir(i % nx, nx) + nx * (ny > 1 ? mir(i / nx, ny) : 0) : i;
		h[i] = field.HH(s) = hv[j];
		field.SS(s) = sv[j];
		field.CC(s) = cv[j];
	}
	CRS_Matrix A;
	A.Build(n);
	for(int i = 0; i < n; ++i) { A(i, i) = 0.0; if(!inside[i]) A.SetAsBC(i); }
	term.SetMatrixA(A, field);
	REQUIRE(term.ConservativeForm());

	Vector<double> Ah(n), y(n);
	A.MatVec(Ah, h);
	y = 0;
	term.AddConservative(y, h, A, field);

	double worst = 0, scale = 0, s = 0, m = 0;
	bool ghostsUntouched = true;
	for(int i = 0; i < n; ++i)
	{
		if(!inside[i]) { if(y[i] != 0.0) ghostsUntouched = false; continue; }
		double row = 0;
		for(int k = 0; k < A.NonZero(i); ++k) row += std::fabs(A.Element(i, k) * h[A.Jcol(i, k)]);
		scale = std::max(scale, row);
		worst = std::max(worst, std::fabs(Ah[i] - y[i]));
		s += y[i]; m += std::fabs(y[i]);
	}
	CHECK(ghostsUntouched);	// the boundary rows are left to the conditions
	agree = scale > 0 ? worst / scale : 0.0;
	sum   = m > 0 ? std::fabs(s) / m : 0.0;
}

//  ConservativeForm of the capillary pressure (vertical = false) or the
//  vertical gravity, in 1-D or 2-D, with edges of kind e
void Conservative(bool twoD, bool vertical, BoundaryCondition::tBoundaryCondition e, bool mirror,
                  double &agree, double &sum)
{
	const Term t = vertical ? tVertical : tLaplace;
	Input inp = MakeInput(t);
	NonDimensionalNumbers nd;
	nd.Build(inp, inp.Initial.SurfaceShape.TotalHeight);
	Input::I_Grid g = MakeGrid(twoD, twoD ? 18 : 28, 14, nd.ExtentScale());
	Shapes sh = {g.Xmax, twoD ? g.Ymax : 1.0, 0.3, false};
	if(twoD)
	{
		Field_WM2D field;
		field.Build(g, FlatSubstrate(), nd.ExtentScale());
		BoundaryCondition2D bc(field.GetGridPtr()->nx(), field.GetGridPtr()->ny(), e, e, e, e);
		if(vertical) { WM2D_Traits::VerticalGravity k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); ConservativeForm<WM2D_Grid>(k, field, sh, mirror, agree, sum); }
		else         { WM2D_Traits::LaplacePressure k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); ConservativeForm<WM2D_Grid>(k, field, sh, mirror, agree, sum); }
		return;
	}
	Field_WM1D field;
	field.Build(g, FlatSubstrate(), nd.ExtentScale());
	BoundaryCondition1D bc(field.GetGridPtr()->nx(), e, e);
	if(vertical) { WM1D_Traits::VerticalGravity k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); ConservativeForm<WM1D_Grid>(k, field, sh, mirror, agree, sum); }
	else         { WM1D_Traits::LaplacePressure k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); ConservativeForm<WM1D_Grid>(k, field, sh, mirror, agree, sum); }
}

//  The 1-D and the 2-D set-up around JacobianError
//  scheme: the face interpolation of the three upwinded terms (in-plane
//  gravity, centrifugal, Marangoni; Numerics.Convection.Height); the other
//  terms have none.
typedef C_Interpolation_base4 IB;
bool LimitedScheme(IB::t_Scheme t) { IB b; b.Build(t); return b.IsLimited(); }

double Error1D(Term t, bool pinned = false, double eps = 1e-6, IB::t_Scheme scheme = IB::KK)
{
	Input inp = MakeInput(t);
	NonDimensionalNumbers nd;
	nd.Build(inp, inp.Initial.SurfaceShape.TotalHeight);
	Input::I_Grid g = MakeGrid(false, 28, 1, nd.ExtentScale());

	Field_WM1D field;
	field.Build(g, FlatSubstrate(), nd.ExtentScale());
	const BoundaryCondition::tBoundaryCondition e = pinned ? BoundaryCondition::Pinning : BoundaryCondition::Symmetry;
	BoundaryCondition1D bc(field.GetGridPtr()->nx(), e, e);
	Shapes sh = {g.Xmax, 1.0, t == tDisjoining ? 0.12 : 0.3, LimitedScheme(scheme)};

	switch(t)
	{
	case tLaplace:     { WM1D_Traits::LaplacePressure   k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); return JacobianError<WM1D_Grid>(k, field, sh, eps); }
	case tVertical:    { WM1D_Traits::VerticalGravity   k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); return JacobianError<WM1D_Grid>(k, field, sh, eps); }
	case tParallel:    { WM1D_Traits::ParallelGravity   k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); return JacobianError<WM1D_Grid>(k, field, sh, eps); }
	case tCentrifugal: { WM1D_Traits::Centrifugal       k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); return JacobianError<WM1D_Grid>(k, field, sh, eps); }
	case tCoriolis:    { WM1D_Traits::CoriolisBody      k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); return JacobianError<WM1D_Grid>(k, field, sh, eps); }
	case tSoluto:      { WM1D_Traits::SolutoCapillarity k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); return JacobianError<WM1D_Grid>(k, field, sh, eps); }
	default:           { WM1D_Traits::DisjoiningPressure k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); return JacobianError<WM1D_Grid>(k, field, sh, eps); }
	}
}

double Error2D(Term t, bool pinned = false, double eps = 1e-6, IB::t_Scheme scheme = IB::KK)
{
	Input inp = MakeInput(t);
	NonDimensionalNumbers nd;
	nd.Build(inp, inp.Initial.SurfaceShape.TotalHeight);
	Input::I_Grid g = MakeGrid(true, 18, 14, nd.ExtentScale());

	Field_WM2D field;
	field.Build(g, FlatSubstrate(), nd.ExtentScale());
	const BoundaryCondition::tBoundaryCondition e = pinned ? BoundaryCondition::Pinning : BoundaryCondition::Symmetry;
	BoundaryCondition2D bc(field.GetGridPtr()->nx(), field.GetGridPtr()->ny(), e, e, e, e);
	Shapes sh = {g.Xmax, g.Ymax, t == tDisjoining ? 0.12 : 0.3, LimitedScheme(scheme)};

	switch(t)
	{
	case tLaplace:     { WM2D_Traits::LaplacePressure   k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); return JacobianError<WM2D_Grid>(k, field, sh, eps); }
	case tVertical:    { WM2D_Traits::VerticalGravity   k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); return JacobianError<WM2D_Grid>(k, field, sh, eps); }
	case tParallel:    { WM2D_Traits::ParallelGravity   k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); return JacobianError<WM2D_Grid>(k, field, sh, eps); }
	case tCorPar:      { WM2D_Traits::CoriolisParallel  k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); return JacobianError<WM2D_Grid>(k, field, sh, eps); }
	case tCentrifugal: { WM2D_Traits::Centrifugal       k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); return JacobianError<WM2D_Grid>(k, field, sh, eps); }
	case tCoriolis:    { WM2D_Traits::CoriolisBody      k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); return JacobianError<WM2D_Grid>(k, field, sh, eps); }
	case tSoluto:      { WM2D_Traits::SolutoCapillarity k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); return JacobianError<WM2D_Grid>(k, field, sh, eps); }
	default:           { WM2D_Traits::DisjoiningPressure k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); return JacobianError<WM2D_Grid>(k, field, sh, eps); }
	}
}

//  WallLeak of an upwinded term (in-plane gravity, centrifugal, Marangoni)
//  on a 1-D or a 2-D grid whose four edges are of kind e
double Leak(bool twoD, Term t, BoundaryCondition::tBoundaryCondition e, IB::t_Scheme scheme)
{
	Input inp = MakeInput(t);
	NonDimensionalNumbers nd;
	nd.Build(inp, inp.Initial.SurfaceShape.TotalHeight);
	Input::I_Grid g = MakeGrid(twoD, twoD ? 18 : 28, 14, nd.ExtentScale());
	Shapes sh = {g.Xmax, twoD ? g.Ymax : 1.0, 0.3, LimitedScheme(scheme)};
	if(twoD)
	{
		Field_WM2D field;
		field.Build(g, FlatSubstrate(), nd.ExtentScale());
		BoundaryCondition2D bc(field.GetGridPtr()->nx(), field.GetGridPtr()->ny(), e, e, e, e);
		switch(t)
		{
		case tParallel:    { WM2D_Traits::ParallelGravity   k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); return WallLeak<WM2D_Grid>(k, field, sh); }
		case tCorPar:      { WM2D_Traits::CoriolisParallel  k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); return WallLeak<WM2D_Grid>(k, field, sh); }
		case tCentrifugal: { WM2D_Traits::Centrifugal       k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); return WallLeak<WM2D_Grid>(k, field, sh); }
		case tCoriolis:    { WM2D_Traits::CoriolisBody      k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); return WallLeak<WM2D_Grid>(k, field, sh); }
		default:           { WM2D_Traits::SolutoCapillarity k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); return WallLeak<WM2D_Grid>(k, field, sh); }
		}
	}
	Field_WM1D field;
	field.Build(g, FlatSubstrate(), nd.ExtentScale());
	BoundaryCondition1D bc(field.GetGridPtr()->nx(), e, e);
	switch(t)
	{
	case tParallel:    { WM1D_Traits::ParallelGravity   k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); return WallLeak<WM1D_Grid>(k, field, sh); }
	//  The 1-D centrifugal term also flings the film out in y (SideOutflow),
	//  which WallLeak takes off as the sink it is
	case tCentrifugal: { WM1D_Traits::Centrifugal       k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); return WallLeak<WM1D_Grid>(k, field, sh); }
	case tCoriolis:    { WM1D_Traits::CoriolisBody      k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); return WallLeak<WM1D_Grid>(k, field, sh); }
	default:           { WM1D_Traits::SolutoCapillarity k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); return WallLeak<WM1D_Grid>(k, field, sh); }
	}
}


//------------------------------------------------------------------
//  The face fluxes of a term (PhysicsTermBase::FaceFlux, SideRate)
//  against its A h: the well-mixed concentration equation carries the
//  solute with them, and the film-height step is A h, so they must be the
//  same operator. Returns, over the interior rows,
//    agree: max |A h - (sum_d +-FaceFlux_d + SideRate)| / max_i sum_j |A_ij h_j|
//    share: max |FaceFlux(s, high face) - FaceFlux(neighbor, low face)|
//           over the interior faces, relative to the largest face flux:
//           the two cells that share a face see the same flux
//------------------------------------------------------------------
template<class Tr, class FieldT, class TermT>
void FaceFluxError(TermT &term, FieldT &field, const Shapes &sh, double &agree, double &share)
{
	typedef typename Tr::Grid Grid;
	typedef typename Tr::Site Site;
	Grid *G = field.GetGridPtr();
	int n = 0;
	for(Site s = G->template First<Site>(); s != G->template Last<Site>(); ++s)
		n = std::max(n, Tr::Index(G, s) + 1);
	std::vector<char> inside(n, 0);
	Vector<double> h(n);
	for(Site s = G->template First<Site>(); s != G->template Last<Site>(); ++s)
	{
		double x, y;
		Tr::SiteXY(G, s, x, y);
		const int i = Tr::Index(G, s);
		h[i] = field.HH(s) = sh.H(x, y);
		field.SS(s) = sh.S(x, y);
		field.CC(s) = sh.C(x, y);
		inside[i] = (G->CheckGhost(s) == Grid::Inside);
	}
	CRS_Matrix A;
	A.Build(n);
	for(int i = 0; i < n; ++i) { A(i, i) = 0.0; if(!inside[i]) A.SetAsBC(i); }
	term.SetMatrixA(A, field);
	Vector<double> Ah(n);
	A.MatVec(Ah, h);
	double worst = 0, scale = 0, fmax = 0, dmax = 0;
	for(Site s = G->template First<Site>(); s != G->template Last<Site>(); ++s)
	{
		const int i = Tr::Index(G, s);
		if(!inside[i]) continue;
		double r = term.SideRate(s, field);
		std::vector<Site> sv(Tr::nStencil);
		G->SetSite(sv, s);
		for(int d = 0; d < Tr::nDir; ++d)
		{
			const double f = term.FaceFlux(s, d, field, sv);
			r += (d % 2 == 0) ? -f : f;
			fmax = std::max(fmax, std::fabs(f));
			if(d % 2 == 1)
			{
				Site a = Tr::Adj(G, s, Tr::Dir(d));
				if(inside[Tr::Index(G, a)])
				{
					std::vector<Site> sa(Tr::nStencil);
					G->SetSite(sa, a);
					dmax = std::max(dmax, std::fabs(f - term.FaceFlux(a, d - 1, field, sa)));
				}
			}
		}
		double row = 0;
		for(int k = 0; k < A.NonZero(i); ++k) row += std::fabs(A.Element(i, k) * h[A.Jcol(i, k)]);
		scale = std::max(scale, row);
		worst = std::max(worst, std::fabs(Ah[i] - r));
	}
	agree = scale > 0 ? worst / scale : 0.0;
	share = fmax > 0 ? dmax / fmax : 0.0;
}

void FaceFlux(bool twoD, Term t, IB::t_Scheme scheme, double &agree, double &share)
{
	Input inp = MakeInput(t);
	NonDimensionalNumbers nd;
	nd.Build(inp, inp.Initial.SurfaceShape.TotalHeight);
	Input::I_Grid g = MakeGrid(twoD, twoD ? 18 : 28, 14, nd.ExtentScale());
	Shapes sh = {g.Xmax, twoD ? g.Ymax : 1.0, t == tDisjoining ? 0.12 : 0.3, LimitedScheme(scheme)};
	const BoundaryCondition::tBoundaryCondition e = BoundaryCondition::Symmetry;
	if(twoD)
	{
		Field_WM2D field;
		field.Build(g, FlatSubstrate(), nd.ExtentScale());
		BoundaryCondition2D bc(field.GetGridPtr()->nx(), field.GetGridPtr()->ny(), e, e, e, e);
		switch(t)
		{
		case tLaplace:     { WM2D_Traits::LaplacePressure   k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); FaceFluxError<WM2D_Grid>(k, field, sh, agree, share); return; }
		case tVertical:    { WM2D_Traits::VerticalGravity   k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); FaceFluxError<WM2D_Grid>(k, field, sh, agree, share); return; }
		case tParallel:    { WM2D_Traits::ParallelGravity   k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); FaceFluxError<WM2D_Grid>(k, field, sh, agree, share); return; }
		case tCorPar:      { WM2D_Traits::CoriolisParallel  k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); FaceFluxError<WM2D_Grid>(k, field, sh, agree, share); return; }
		case tCentrifugal: { WM2D_Traits::Centrifugal       k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); FaceFluxError<WM2D_Grid>(k, field, sh, agree, share); return; }
		case tCoriolis:    { WM2D_Traits::CoriolisBody      k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); FaceFluxError<WM2D_Grid>(k, field, sh, agree, share); return; }
		case tSoluto:      { WM2D_Traits::SolutoCapillarity k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); FaceFluxError<WM2D_Grid>(k, field, sh, agree, share); return; }
		default:           { WM2D_Traits::DisjoiningPressure k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); FaceFluxError<WM2D_Grid>(k, field, sh, agree, share); return; }
		}
	}
	Field_WM1D field;
	field.Build(g, FlatSubstrate(), nd.ExtentScale());
	BoundaryCondition1D bc(field.GetGridPtr()->nx(), e, e);
	switch(t)
	{
	case tLaplace:     { WM1D_Traits::LaplacePressure   k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); FaceFluxError<WM1D_Grid>(k, field, sh, agree, share); return; }
	case tVertical:    { WM1D_Traits::VerticalGravity   k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); FaceFluxError<WM1D_Grid>(k, field, sh, agree, share); return; }
	case tParallel:    { WM1D_Traits::ParallelGravity   k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); FaceFluxError<WM1D_Grid>(k, field, sh, agree, share); return; }
	case tCentrifugal: { WM1D_Traits::Centrifugal       k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); FaceFluxError<WM1D_Grid>(k, field, sh, agree, share); return; }
	case tCoriolis:    { WM1D_Traits::CoriolisBody      k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); FaceFluxError<WM1D_Grid>(k, field, sh, agree, share); return; }
	case tSoluto:      { WM1D_Traits::SolutoCapillarity k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); k.SetConvectionScheme(scheme); FaceFluxError<WM1D_Grid>(k, field, sh, agree, share); return; }
	default:           { WM1D_Traits::DisjoiningPressure k; k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc); FaceFluxError<WM1D_Grid>(k, field, sh, agree, share); return; }
	}
}

}	// namespace

//  The central difference is exact to O(eps^2) ~ 1e-12 here, and rounding in
//  R(h +- eps v) / 2 eps costs about 1e-10. A term whose Jacobian leaves
//  anything out is off by the size of what it leaves out: the three faults
//  this test found were 2e-2, 3e-2 and 0.5.
const double kTol = 1e-7;

TEST_CASE("Jacobian: every term, 1-D, against the finite difference")
{
	const Term all[] = {tLaplace, tVertical, tParallel, tCentrifugal, tSoluto, tDisjoining};
	for(Term t : all)
	{
		CAPTURE(Name(t));
		CHECK(Error1D(t) < kTol);
	}
}

TEST_CASE("Jacobian: every term, 2-D, against the finite difference")
{
	const Term all[] = {tLaplace, tVertical, tParallel, tCentrifugal, tSoluto, tDisjoining};
	for(Term t : all)
	{
		CAPTURE(Name(t));
		CHECK(Error2D(t) < kTol);
	}
}

TEST_CASE("Jacobian: the capillary term next to a pinned edge")
{
	//  The faces on a pinned edge carry no flux, in A and in J alike
	CHECK(Error1D(tLaplace, true) < kTol);
	CHECK(Error2D(tLaplace, true) < kTol);
}

TEST_CASE("Jacobian: the upwinded terms with every convection scheme")
{
	//  Numerics.Convection.Height. The limited schemes carry the exact
	//  derivative of the limiter in the Jacobian. They are tested on the
	//  film with fronts (Shapes::front), where no face sits within the
	//  finite difference's step of one of the limiter's kinks; the step is
	//  1e-7, since van Leer's curvature, 1/(a + b) at a face with small
	//  differences a and b, makes the central difference itself 4e-7 off
	//  at 1e-6 in 2-D (its error falls as the step squared: 4e-5, 4e-7,
	//  4e-9 at 1e-5, 1e-6, 1e-7).
	const Term up[] = {tParallel, tCentrifugal, tSoluto};
	const IB::t_Scheme all[] = {IB::KK, IB::Upwind_3rd, IB::Central_4th, IB::QUICK,
	                            IB::Upwind_1st, IB::Koren, IB::VanLeer};
	for(IB::t_Scheme sc : all)
		for(Term t : up)
		{
			CAPTURE(IB::Key(sc));
			CAPTURE(Name(t));
			const double eps = LimitedScheme(sc) ? 1e-7 : 1e-6;
			CHECK(Error1D(t, false, eps, sc) < kTol);
			CHECK(Error2D(t, false, eps, sc) < kTol);
			//  and with the wall faces, which carry no flux, on pinned edges
			CHECK(Error1D(t, true, eps, sc) < kTol);
			CHECK(Error2D(t, true, eps, sc) < kTol);
		}
}

TEST_CASE("Upwinded terms: no flux through a Symmetry or a Pinning wall")
{
	//  Each upwinded term gives a wall face zero mobility. With the face
	//  value of the film taken from the ghosts at a wall -- a Symmetry ghost
	//  mirrors the film, so the face value is the film at the wall -- the
	//  in-plane body forces would put liquid through it (VolErr -5.9e-5 over
	//  0.2 s, tools/proptest.py). On a grid open at an edge
	//  (Periodic stands in for it here: the shapes are not periodic) the
	//  sum is of the order of the terms themselves, which shows the test
	//  can see a leak.
	const Term up[] = {tParallel, tCentrifugal, tSoluto};
	const IB::t_Scheme all[] = {IB::KK, IB::Upwind_3rd, IB::Central_4th, IB::QUICK, IB::Upwind_2nd,
	                            IB::Central_2nd, IB::Upwind_1st, IB::Koren, IB::VanLeer};
	const BoundaryCondition::tBoundaryCondition walls[] = {BoundaryCondition::Symmetry, BoundaryCondition::Pinning};
	for(IB::t_Scheme sc : all)
		for(Term t : up)
			for(BoundaryCondition::tBoundaryCondition e : walls)
			{
				CAPTURE(IB::Key(sc));
				CAPTURE(Name(t));
				CAPTURE((int)e);
				CHECK(Leak(false, t, e, sc) < 1e-13);
				CHECK(Leak(true,  t, e, sc) < 1e-13);
			}
	CHECK(Leak(false, tParallel, BoundaryCondition::Periodic, IB::KK) > 1e-3);
	CHECK(Leak(true,  tParallel, BoundaryCondition::Periodic, IB::KK) > 1e-3);
}

TEST_CASE("Capillary and vertical gravity: A h face by face is A h, and closed boxes keep their volume")
{
	//  The Newton iteration takes A h of these two terms from
	//  AddConservative (HeightEquationBase::ApplyA), the Jacobian from the
	//  entries of A. The two must be the same operator: agreement to
	//  rounding of the entries times h, on a film and a substrate that are
	//  not flat with a concentration that varies, in 1-D and 2-D (with the
	//  cross term of the capillary flux), next to Symmetry, Periodic and
	//  Pinning edges.
	const BoundaryCondition::tBoundaryCondition edges[] = {
		BoundaryCondition::Symmetry, BoundaryCondition::Periodic, BoundaryCondition::Pinning};
	for(int twoD = 0; twoD < 2; ++twoD)
	for(int vert = 0; vert < 2; ++vert)
	for(BoundaryCondition::tBoundaryCondition e : edges)
	{
		CAPTURE(twoD); CAPTURE(vert); CAPTURE((int)e);
		double agree = 1, sum = 1;
		Conservative(twoD == 1, vert == 1, e, false, agree, sum);
		CHECK(agree < 1e-13);
		//  With mirror ghosts (what Symmetry gives) the box is closed: the
		//  sum over the cells is the rounding of the face fluxes. A pinned
		//  edge closes the capillary flux on its own.
		Conservative(twoD == 1, vert == 1, e, true, agree, sum);
		CHECK(agree < 1e-13);
		CHECK(sum < 1e-14);
	}
	//  The capillary term with Pinning edges and ghosts that are not a
	//  mirror: the pinned faces carry nothing
	for(int twoD = 0; twoD < 2; ++twoD)
	{
		double agree = 1, sum = 1;
		Conservative(twoD == 1, false, BoundaryCondition::Pinning, false, agree, sum);
		CHECK(sum < 1e-14);
	}
	//  ... while an open edge, with the same ghosts, shows a flux
	{
		double agree = 1, sum = 0;
		Conservative(true, false, BoundaryCondition::Symmetry, false, agree, sum);
		CHECK(sum > 1e-6);
	}
}

TEST_CASE("Face fluxes: every term's FaceFlux is its A h, one flux per face")
{
	//  The well-mixed concentration equation carries the solute with the
	//  volume flux of each face (HeightEquationBase::FaceVolumeFluxes); a
	//  uniform concentration stays uniform only if those are the fluxes of
	//  the film-height equation. Every term, every face interpolation of the
	//  upwinded ones, 1-D (with the sideways outflow of the centrifugal
	//  term) and 2-D, on a film, a substrate and a concentration that vary.
	const Term all[] = {tLaplace, tVertical, tParallel, tCentrifugal, tSoluto, tDisjoining};
	const IB::t_Scheme schemes[] = {IB::KK, IB::Upwind_3rd, IB::Central_4th, IB::QUICK,
	                                IB::Upwind_1st, IB::Koren, IB::VanLeer};
	for(Term t : all)
		for(IB::t_Scheme sc : schemes)
		{
			if(!(t == tParallel || t == tCentrifugal || t == tSoluto) && sc != IB::KK) continue;
			for(int twoD = 0; twoD < 2; ++twoD)
			{
				CAPTURE(Name(t)); CAPTURE(IB::Key(sc)); CAPTURE(twoD);
				double agree = 1, share = 1;
				FaceFlux(twoD == 1, t, sc, agree, share);
				CHECK(agree < 1e-13);
				CHECK(share < 1e-13);
			}
		}
}


//--------------------------------------------------------------------------
//  The same with Navier slip (Mobility.h): the mobility h^3 + 3 Lambda h^2,
//  the shear mobility h^2 + 2 Lambda h, the face mobility of the capillary
//  term from g(h) = int dh / D(h). Two slip lengths against the film scale
//  h0 = 10 um: 3 um (Lambda = 0.3, a / h about 1 to 10: g as written) and
//  10 nm (Lambda = 1e-3, a / h below 0.1: g from its series). The series
//  of D_f for two nearly equal heights, which these films do not reach, is
//  tested on its own in test_positivity_mobility.cpp.
//--------------------------------------------------------------------------
namespace {
const double kSlips[] = {3e-6, 1e-8};
}

TEST_CASE("Slip: the Jacobian of every term, 1-D and 2-D, and next to a pinned edge")
{
	const Term all[] = {tLaplace, tVertical, tParallel, tCentrifugal, tSoluto, tDisjoining};
	for(double len : kSlips)
	{
		SlipScope slip(len);
		for(Term t : all)
		{
			CAPTURE(len); CAPTURE(Name(t));
			CHECK(Error1D(t) < kTol);
			CHECK(Error2D(t) < kTol);
		}
		CHECK(Error1D(tLaplace, true) < kTol);
		CHECK(Error2D(tLaplace, true) < kTol);
	}
}

TEST_CASE("Slip: the upwinded terms with every convection scheme")
{
	const Term up[] = {tParallel, tCentrifugal, tSoluto};
	const IB::t_Scheme all[] = {IB::KK, IB::Upwind_3rd, IB::Central_4th, IB::QUICK,
	                            IB::Upwind_1st, IB::Koren, IB::VanLeer};
	SlipScope slip(kSlips[0]);
	for(IB::t_Scheme sc : all)
		for(Term t : up)
		{
			CAPTURE(IB::Key(sc)); CAPTURE(Name(t));
			const double eps = LimitedScheme(sc) ? 1e-7 : 1e-6;
			CHECK(Error1D(t, false, eps, sc) < kTol);
			CHECK(Error2D(t, false, eps, sc) < kTol);
			CHECK(Error1D(t, true, eps, sc) < kTol);
			CHECK(Error2D(t, true, eps, sc) < kTol);
		}
}

TEST_CASE("Slip: no flux through a wall, A h face by face, one flux per face")
{
	const Term up[] = {tParallel, tCentrifugal, tSoluto};
	const IB::t_Scheme upw[] = {IB::KK, IB::Koren, IB::VanLeer, IB::Upwind_1st};
	const BoundaryCondition::tBoundaryCondition walls[] = {BoundaryCondition::Symmetry, BoundaryCondition::Pinning};
	const Term all[] = {tLaplace, tVertical, tParallel, tCentrifugal, tSoluto, tDisjoining};
	for(double len : kSlips)
	{
		SlipScope slip(len);
		CAPTURE(len);
		for(IB::t_Scheme sc : upw)
			for(Term t : up)
				for(BoundaryCondition::tBoundaryCondition e : walls)
				{
					CAPTURE(IB::Key(sc)); CAPTURE(Name(t)); CAPTURE((int)e);
					CHECK(Leak(false, t, e, sc) < 1e-13);
					CHECK(Leak(true,  t, e, sc) < 1e-13);
				}
		const BoundaryCondition::tBoundaryCondition edges[] = {
			BoundaryCondition::Symmetry, BoundaryCondition::Periodic, BoundaryCondition::Pinning};
		for(int twoD = 0; twoD < 2; ++twoD)
		for(int vert = 0; vert < 2; ++vert)
		for(BoundaryCondition::tBoundaryCondition e : edges)
		{
			CAPTURE(twoD); CAPTURE(vert); CAPTURE((int)e);
			double agree = 1, sum = 1;
			Conservative(twoD == 1, vert == 1, e, true, agree, sum);
			CHECK(agree < 1e-13);
			CHECK(sum < 1e-14);
		}
		for(Term t : all)
			for(IB::t_Scheme sc : upw)
			{
				if(!(t == tParallel || t == tCentrifugal || t == tSoluto) && sc != IB::KK) continue;
				for(int twoD = 0; twoD < 2; ++twoD)
				{
					CAPTURE(Name(t)); CAPTURE(IB::Key(sc)); CAPTURE(twoD);
					double agree = 1, share = 1;
					FaceFlux(twoD == 1, t, sc, agree, share);
					CHECK(agree < 1e-13);
					CHECK(share < 1e-13);
				}
			}
	}
}


//--------------------------------------------------------------------------
//  The centrifugal term with the arm frozen (Physics.Centrifugal.Arm): a
//  uniform body force and the spin-off sink 2 Mag h^3/mu on the diagonal,
//  in 1-D and 2-D. The arm, 0.4 mm, is of the size of the arm x - x0 of
//  the cases above, so that the flux weighs the same.
//--------------------------------------------------------------------------
TEST_CASE("Frozen arm: Jacobian, walls, one flux per face (sink in SideRate), with and without slip")
{
	ArmScope arm(0.4e-3);
	const IB::t_Scheme all[] = {IB::KK, IB::Upwind_3rd, IB::Central_4th, IB::QUICK,
	                            IB::Upwind_1st, IB::Koren, IB::VanLeer};
	const BoundaryCondition::tBoundaryCondition walls[] = {BoundaryCondition::Symmetry, BoundaryCondition::Pinning};
	for(int sl = 0; sl < 2; ++sl)
	{
		SlipScope slip(sl ? kSlips[0] : 0.0);
		CAPTURE(sl);
		CHECK(Error1D(tCentrifugal) < kTol);
		CHECK(Error2D(tCentrifugal) < kTol);
		for(IB::t_Scheme sc : all)
		{
			CAPTURE(IB::Key(sc));
			const double eps = LimitedScheme(sc) ? 1e-7 : 1e-6;
			CHECK(Error1D(tCentrifugal, false, eps, sc) < kTol);
			CHECK(Error2D(tCentrifugal, false, eps, sc) < kTol);
			CHECK(Error1D(tCentrifugal, true, eps, sc) < kTol);
			CHECK(Error2D(tCentrifugal, true, eps, sc) < kTol);
			for(BoundaryCondition::tBoundaryCondition e : walls)
			{
				CAPTURE((int)e);
				CHECK(Leak(false, tCentrifugal, e, sc) < 1e-13);
				CHECK(Leak(true,  tCentrifugal, e, sc) < 1e-13);
			}
			for(int twoD = 0; twoD < 2; ++twoD)
			{
				CAPTURE(twoD);
				double agree = 1, share = 1;
				FaceFlux(twoD == 1, tCentrifugal, sc, agree, share);
				CHECK(agree < 1e-13);
				CHECK(share < 1e-13);
			}
		}
	}
}


//--------------------------------------------------------------------------
//  The Coriolis mobility (Physics.Centrifugal.Coriolis; Mobility.h,
//  CoriolisProfile.h): every term with the Ekman factors in its mobility,
//  and the flux across the forces of the frame (CoriolisBodyKernel: in
//  1-D the Euler force turned outwards, with its side outflow), for both
//  senses of rotation, with the arm from the axis and frozen. 2-D is
//  refused at the input check for now; the terms are tested there as they
//  stand.
//--------------------------------------------------------------------------
TEST_CASE("Coriolis: Jacobian of every term, walls, one flux per face, both senses, arm free and frozen")
{
	const Term all[] = {tLaplace, tVertical, tParallel, tCentrifugal, tSoluto, tDisjoining, tCoriolis};
	const Term up[] = {tParallel, tCentrifugal, tSoluto, tCoriolis};
	const IB::t_Scheme schemes[] = {IB::KK, IB::Upwind_3rd, IB::Central_4th, IB::QUICK,
	                                IB::Upwind_1st, IB::Koren, IB::VanLeer};
	const BoundaryCondition::tBoundaryCondition walls[] = {BoundaryCondition::Symmetry, BoundaryCondition::Pinning};
	for(double sign : {1.0, -1.0})
	for(int fz = 0; fz < 2; ++fz)
	{
		CoriolisScope cor(sign);
		ArmScope arm(fz ? 0.4e-3 : 0.0);
		CAPTURE(sign); CAPTURE(fz);
		for(Term t : all)
		{
			CAPTURE(Name(t));
			CHECK(Error1D(t) < kTol);
			CHECK(Error2D(t) < kTol);
		}
		CHECK(Error1D(tLaplace, true) < kTol);
		for(IB::t_Scheme sc : schemes)
			for(Term t : up)
			{
				CAPTURE(IB::Key(sc)); CAPTURE(Name(t));
				const double eps = LimitedScheme(sc) ? 1e-7 : 1e-6;
				CHECK(Error1D(t, false, eps, sc) < kTol);
				CHECK(Error2D(t, false, eps, sc) < kTol);
				CHECK(Error1D(t, true, eps, sc) < kTol);
				CHECK(Error2D(t, true, eps, sc) < kTol);
				for(BoundaryCondition::tBoundaryCondition e : walls)
				{
					CAPTURE((int)e);
					CHECK(Leak(false, t, e, sc) < 1e-13);
					CHECK(Leak(true,  t, e, sc) < 1e-13);
				}
				for(int twoD = 0; twoD < 2; ++twoD)
				{
					CAPTURE(twoD);
					double agree = 1, share = 1;
					FaceFlux(twoD == 1, t, sc, agree, share);
					CHECK(agree < 1e-13);
					CHECK(share < 1e-13);
				}
			}
	}
}


//--------------------------------------------------------------------------
//  The 2-D flux across the gradient with the Coriolis factors
//  (CoriolisCrossKernel2D): the capillary pressure, the vertical gravity,
//  the disjoining pressure and the Marangoni flux, all on, across the
//  gradient of each. Its Jacobian against the finite difference; no flux
//  through a wall (closed box); A h face by face is A h and a closed box
//  keeps its volume; FaceFlux is A h, one flux per face.
//--------------------------------------------------------------------------
namespace {
template<class F>
void WithCross(BoundaryCondition::tBoundaryCondition e, F f)
{
	Input inp = MakeInput(tCross);
	NonDimensionalNumbers nd;
	nd.Build(inp, inp.Initial.SurfaceShape.TotalHeight);
	Input::I_Grid g = MakeGrid(true, 18, 14, nd.ExtentScale());
	Field_WM2D field;
	field.Build(g, FlatSubstrate(), nd.ExtentScale());
	BoundaryCondition2D bc(field.GetGridPtr()->nx(), field.GetGridPtr()->ny(), e, e, e, e);
	Shapes sh = {g.Xmax, g.Ymax, 0.15, false};
	WM2D_Traits::CoriolisCross k;
	k.Build(inp.Physics, field.GetGridPtr(), &nd, &bc);
	REQUIRE(k.Enabled());
	f(k, field, sh);
}
}

TEST_CASE("Coriolis 2-D: the flux across the gradient, Jacobian, walls, conservative form, face fluxes")
{
	const BoundaryCondition::tBoundaryCondition walls[] = {BoundaryCondition::Symmetry, BoundaryCondition::Pinning};
	for(double sign : {1.0, -1.0})
	{
		CoriolisScope cor(sign);
		CAPTURE(sign);
		for(BoundaryCondition::tBoundaryCondition e : walls)
		{
			CAPTURE((int)e);
			WithCross(e, [](WM2D_Traits::CoriolisCross &k, Field_WM2D &field, const Shapes &sh)
			{
				CHECK(JacobianError<WM2D_Grid>(k, field, sh, 1e-6) < kTol);
				CHECK(WallLeak<WM2D_Grid>(k, field, sh) < 1e-13);
				double agree = 1, share = 1;
				FaceFluxError<WM2D_Grid>(k, field, sh, agree, share);
				CHECK(agree < 1e-13);
				CHECK(share < 1e-13);
				double ag = 1, sum = 1;
				ConservativeForm<WM2D_Grid>(k, field, sh, true, ag, sum);
				CHECK(ag < 1e-13);
				CHECK(sum < 1e-14);
			});
		}
		//  On a grid open at its edges (Periodic over shapes that are not)
		//  the sum shows the flux, so the test can see one
		WithCross(BoundaryCondition::Periodic, [](WM2D_Traits::CoriolisCross &k, Field_WM2D &field, const Shapes &sh)
		{ CHECK(WallLeak<WM2D_Grid>(k, field, sh) > 1e-6); });
	}
}


TEST_CASE("Coriolis 2-D: the in-plane gravity across g, Jacobian, walls, face fluxes, every scheme")
{
	const IB::t_Scheme schemes[] = {IB::KK, IB::Upwind_3rd, IB::Central_4th, IB::QUICK,
	                                IB::Upwind_1st, IB::Koren, IB::VanLeer};
	const BoundaryCondition::tBoundaryCondition walls[] = {BoundaryCondition::Symmetry, BoundaryCondition::Pinning};
	for(double sign : {1.0, -1.0})
	{
		CoriolisScope cor(sign);
		CAPTURE(sign);
		for(IB::t_Scheme sc : schemes)
		{
			CAPTURE(IB::Key(sc));
			const double eps = LimitedScheme(sc) ? 1e-7 : 1e-6;
			CHECK(Error2D(tCorPar, false, eps, sc) < kTol);
			CHECK(Error2D(tCorPar, true, eps, sc) < kTol);
			for(BoundaryCondition::tBoundaryCondition e : walls)
				CHECK(Leak(true, tCorPar, e, sc) < 1e-13);
			double agree = 1, share = 1;
			FaceFlux(true, tCorPar, sc, agree, share);
			CHECK(agree < 1e-13);
			CHECK(share < 1e-13);
		}
		CHECK(Leak(true, tCorPar, BoundaryCondition::Periodic, IB::KK) > 1e-3);
	}
}


//--------------------------------------------------------------------------
//  A generalized Newtonian viscosity ([Fluid.Rheology]; RheologyKernel.h):
//  every term on at once, the factors of every face from the stress state
//  they make together. The Jacobian of the whole (the terms' own, with the
//  factors constant, and what the rheology kernel adds for their change)
//  against the finite difference of the sum of A h.
//--------------------------------------------------------------------------
namespace {
template<class Tr, class FieldT, class Terms>
double JacobianErrorMulti(Terms &terms, FieldT &field, const Shapes &sh, double eps)
{
	typedef typename Tr::Grid Grid;
	typedef typename Tr::Site Site;
	Grid *G = field.GetGridPtr();
	int n = 0;
	for(Site s = G->template First<Site>(); s != G->template Last<Site>(); ++s)
		n = std::max(n, Tr::Index(G, s) + 1);
	std::vector<double> h0(n, 0.0), v(n, 0.0);
	std::vector<char> inside(n, 0);
	for(Site s = G->template First<Site>(); s != G->template Last<Site>(); ++s)
	{
		double x, y;
		Tr::SiteXY(G, s, x, y);
		const int i = Tr::Index(G, s);
		h0[i] = sh.H(x, y);
		field.HH(s) = h0[i];
		field.SS(s) = sh.S(x, y);
		field.CC(s) = sh.C(x, y);
		inside[i] = (G->CheckGhost(s) == Grid::Inside);
		if(inside[i]) v[i] = sh.V(i);
	}
	auto setH = [&](double e)
	{
		for(Site s = G->template First<Site>(); s != G->template Last<Site>(); ++s)
		{ const int i = Tr::Index(G, s); field.HH(s) = h0[i] + e * v[i]; }
	};
	auto assembleA = [&](CRS_Matrix &A)
	{
		A.Build(n);
		for(int i = 0; i < n; ++i) { A(i, i) = 0.0; if(!inside[i]) A.SetAsBC(i); }
		for(auto *t : terms) if(t->Enabled()) t->SetMatrixA(A, field);
	};
	auto residual = [&](double e, Vector<double> &R)
	{
		setH(e);
		CRS_Matrix A;
		assembleA(A);
		Vector<double> h(n);
		for(int i = 0; i < n; ++i) h[i] = h0[i] + e * v[i];
		R.resize(n);
		A.MatVec(R, h);
	};
	setH(0.0);
	CRS_Matrix J;
	assembleA(J);
	for(auto *t : terms) if(t->Enabled()) t->SetJacobiMatrix(J, field);
	Vector<double> vv(n), Jv(n);
	for(int i = 0; i < n; ++i) vv[i] = v[i];
	J.MatVec(Jv, vv);
	Vector<double> Rp(n), Rm(n);
	residual(+eps, Rp);
	residual(-eps, Rm);
	setH(0.0);
	double worst = 0, scale = 0;
	for(int i = 0; i < n; ++i)
	{
		if(!inside[i]) continue;
		const double fd = (Rp[i] - Rm[i]) / (2.0 * eps);
		scale = std::max(scale, std::fabs(fd));
		worst = std::max(worst, std::fabs(Jv[i] - fd));
	}
	return scale > 0 ? worst / scale : 0.0;
}

//  Every term and the rheology kernel, 1-D or 2-D
template<class Traits, class FieldT, class BCT>
double RheoError(bool twoD, BoundaryCondition::tBoundaryCondition e, IB::t_Scheme scheme, double eps, Term only = tAll)
{
	typedef typename Traits::Physics::Tr Gr;
	Input inp = MakeInput(only);
	NonDimensionalNumbers nd;
	nd.Build(inp, inp.Initial.SurfaceShape.TotalHeight);
	Input::I_Grid g = MakeGrid(twoD, twoD ? 18 : 28, 14, nd.ExtentScale());
	FieldT field;
	field.Build(g, FlatSubstrate(), nd.ExtentScale());
	BCT *bc = nullptr;
	if constexpr (std::is_same<BCT, BoundaryCondition2D>::value)
		bc = new BCT(field.GetGridPtr()->nx(), field.GetGridPtr()->ny(), e, e, e, e);
	else
		bc = new BCT(field.GetGridPtr()->nx(), e, e);
	Shapes sh = {g.Xmax, twoD ? g.Ymax : 1.0, 0.15, LimitedScheme(scheme)};
	RheologyKernel<Gr> rh;
	typename Traits::LaplacePressure lp; typename Traits::VerticalGravity vg; typename Traits::ParallelGravity pg;
	typename Traits::Centrifugal cf; typename Traits::SolutoCapillarity sc; typename Traits::DisjoiningPressure dp;
	rh.Build(inp.Physics, field.GetGridPtr(), &nd, bc);
	lp.Build(inp.Physics, field.GetGridPtr(), &nd, bc); vg.Build(inp.Physics, field.GetGridPtr(), &nd, bc);
	pg.Build(inp.Physics, field.GetGridPtr(), &nd, bc); cf.Build(inp.Physics, field.GetGridPtr(), &nd, bc);
	sc.Build(inp.Physics, field.GetGridPtr(), &nd, bc); dp.Build(inp.Physics, field.GetGridPtr(), &nd, bc);
	pg.SetConvectionScheme(scheme); cf.SetConvectionScheme(scheme); sc.SetConvectionScheme(scheme);
	std::vector<PhysicsTermBase<Gr>*> all = {&rh, &lp, &vg, &pg, &sc, &cf, &dp};
	for(auto *t : all) t->SetRheology(rh.Table());
	std::vector<PhysicsTermBase<Gr>*> gt = {&lp, &vg, &pg, &cf, &dp};
	rh.SetTerms(gt, &sc, &cf);
	if(gRheo != "Newtonian") REQUIRE(rh.Enabled());
	const double err = JacobianErrorMulti<Gr>(all, field, sh, eps);
	delete bc;
	return err;
}
}

TEST_CASE("Rheology: the Jacobian of every term with a generalized Newtonian viscosity")
{
	struct M { const char *m; double a, b, c; };
	//  Ellis with tau_1/2 of the order of the stresses here (the factors
	//  run from 1 to about 4), alpha 2.6 and 1.5; Carreau shear thinning
	const M models[] = {{"Ellis", 2.0e3, 2.6, 0}, {"Ellis", 2.0e3, 1.5, 0}, {"Carreau", 3.0e-3, 0.4, 0.01}};
	const BoundaryCondition::tBoundaryCondition walls[] = {BoundaryCondition::Symmetry, BoundaryCondition::Pinning};
	for(const M &md : models)
	for(int fz = 0; fz < 2; ++fz)
	{
		RheoScope rs(md.m, md.a, md.b, md.c);
		ArmScope arm(fz ? 0.4e-3 : 0.0);
		CAPTURE(md.m); CAPTURE(md.b); CAPTURE(fz);
		for(BoundaryCondition::tBoundaryCondition e : walls)
		{
			CAPTURE((int)e);
			CHECK(RheoError<WM1D_Traits, Field_WM1D, BoundaryCondition1D>(false, e, IB::KK, 1e-6) < kTol);
			CHECK(RheoError<WM2D_Traits, Field_WM2D, BoundaryCondition2D>(true, e, IB::KK, 1e-6) < kTol);
		}
	}
}


//--------------------------------------------------------------------------
//  The memo of the rheology kernel (a face or a cell whose inputs are those
//  of its last integrals, bit for bit, takes them again) changes no bit: A
//  and the Jacobian over a sequence of fields -- the same field again, a
//  field changed in part of the cells, a field changed everywhere -- with
//  the memo and with every integral worked out anew. (A memo that compared
//  only part of its inputs fails it.)
//--------------------------------------------------------------------------
namespace {
template<class Traits, class FieldT, class BCT>
std::vector<double> RheoMemoSequence(bool twoD)
{
	typedef typename Traits::Physics::Tr Gr;
	typedef typename Gr::Site Site;
	Input inp = MakeInput(tAll);
	NonDimensionalNumbers nd;
	nd.Build(inp, inp.Initial.SurfaceShape.TotalHeight);
	Input::I_Grid g = MakeGrid(twoD, twoD ? 18 : 28, 14, nd.ExtentScale());
	FieldT field;
	field.Build(g, FlatSubstrate(), nd.ExtentScale());
	const BoundaryCondition::tBoundaryCondition e = BoundaryCondition::Symmetry;
	BCT *bc = nullptr;
	if constexpr (std::is_same<BCT, BoundaryCondition2D>::value)
		bc = new BCT(field.GetGridPtr()->nx(), field.GetGridPtr()->ny(), e, e, e, e);
	else
		bc = new BCT(field.GetGridPtr()->nx(), e, e);
	Shapes sh = {g.Xmax, twoD ? g.Ymax : 1.0, 0.15, LimitedScheme(IB::KK)};
	RheologyKernel<Gr> rh;
	typename Traits::LaplacePressure lp; typename Traits::VerticalGravity vg; typename Traits::ParallelGravity pg;
	typename Traits::Centrifugal cf; typename Traits::SolutoCapillarity sc; typename Traits::DisjoiningPressure dp;
	rh.Build(inp.Physics, field.GetGridPtr(), &nd, bc);
	lp.Build(inp.Physics, field.GetGridPtr(), &nd, bc); vg.Build(inp.Physics, field.GetGridPtr(), &nd, bc);
	pg.Build(inp.Physics, field.GetGridPtr(), &nd, bc); cf.Build(inp.Physics, field.GetGridPtr(), &nd, bc);
	sc.Build(inp.Physics, field.GetGridPtr(), &nd, bc); dp.Build(inp.Physics, field.GetGridPtr(), &nd, bc);
	pg.SetConvectionScheme(IB::KK); cf.SetConvectionScheme(IB::KK); sc.SetConvectionScheme(IB::KK);
	std::vector<PhysicsTermBase<Gr>*> all = {&rh, &lp, &vg, &pg, &sc, &cf, &dp};
	for(auto *t : all) t->SetRheology(rh.Table());
	std::vector<PhysicsTermBase<Gr>*> gt = {&lp, &vg, &pg, &cf, &dp};
	rh.SetTerms(gt, &sc, &cf);
	REQUIRE(rh.Enabled());
	auto *G = field.GetGridPtr();
	int n = 0;
	for(Site s = G->template First<Site>(); s != G->template Last<Site>(); ++s)
		n = std::max(n, Gr::Index(G, s) + 1);
	std::vector<char> inside(n, 0);
	//  The fields: 0 the base, 1 the same, 2 changed in the first quarter of
	//  the cells, 3 changed in the second half instead, 4 the base again:
	//  each time some faces and cells see the inputs of their last
	//  integrals again and some do not
	auto setField = [&](int k)
	{
		for(Site s = G->template First<Site>(); s != G->template Last<Site>(); ++s)
		{
			double x, y;
			Gr::SiteXY(G, s, x, y);
			const int i = Gr::Index(G, s);
			inside[i] = (G->CheckGhost(s) == Gr::Grid::Inside);
			double d = 0;
			if(k == 2 && 4*i < n) d = 1e-3 * std::sin(0.37 * i);
			if(k == 3 && 2*i > n) d = 2e-3 * std::cos(0.23 * i);
			field.HH(s) = sh.H(x, y) * (1.0 + d);
			field.SS(s) = sh.S(x, y);
			field.CC(s) = sh.C(x, y);
		}
	};
	std::vector<double> out;
	CRS_Matrix A, J;
	for(int k : {0, 1, 2, 3, 4})
	{
		setField(k);
		A.Build(n);
		for(int i = 0; i < n; ++i) { A(i, i) = 0.0; if(!inside[i]) A.SetAsBC(i); }
		for(auto *t : all) if(t->Enabled()) t->SetMatrixA(A, field);
		J.Build(n);
		for(int i = 0; i < n; ++i) { J(i, i) = 0.0; if(!inside[i]) J.SetAsBC(i); }
		for(auto *t : all) if(t->Enabled()) t->SetMatrixA(J, field);
		for(auto *t : all) if(t->Enabled()) t->SetJacobiMatrix(J, field);
		for(const CRS_Matrix *m : {&A, &J})
		{
			const double *v = m->ValuesData();
			out.insert(out.end(), v, v + m->NonZero());
		}
	}
	delete bc;
	return out;
}
}

TEST_CASE("Rheology: the memo of the integrals changes no bit")
{
	struct M { const char *m; double a, b, c; };
	const M models[] = {{"Ellis", 2.0e3, 2.6, 0}, {"Carreau", 3.0e-3, 0.4, 0.01}};
	for(const M &md : models)
	for(int fz = 0; fz < 2; ++fz)
	{
		RheoScope rs(md.m, md.a, md.b, md.c);
		ArmScope arm(fz ? 0.4e-3 : 0.0);
		CAPTURE(md.m); CAPTURE(fz);
		for(int twoD = 0; twoD < 2; ++twoD)
		{
			CAPTURE(twoD);
			auto run = [&](bool off)
			{
				RheologyKernel<WM1D_Traits::Physics::Tr>::MemoOff = off;
				RheologyKernel<WM2D_Traits::Physics::Tr>::MemoOff = off;
				std::vector<double> v = twoD
					? RheoMemoSequence<WM2D_Traits, Field_WM2D, BoundaryCondition2D>(true)
					: RheoMemoSequence<WM1D_Traits, Field_WM1D, BoundaryCondition1D>(false);
				RheologyKernel<WM1D_Traits::Physics::Tr>::MemoOff = false;
				RheologyKernel<WM2D_Traits::Physics::Tr>::MemoOff = false;
				return v;
			};
			const std::vector<double> on = run(false), off = run(true);
			REQUIRE(on.size() == off.size());
			REQUIRE(!on.empty());
			CHECK(std::memcmp(on.data(), off.data(), sizeof(double) * on.size()) == 0);
		}
	}
}


//--------------------------------------------------------------------------
//  The full curvature (Physics.LaplacePressure.Curvature = "full";
//  Curvature.h) on films with slopes of order 1: the Jacobian of the
//  capillary term (and next to a pinned edge), A h face by face is A h and
//  a closed box keeps its volume, FaceFlux is A h, one flux per face; the
//  flux across the gradient with the Coriolis factors and the factors of a
//  generalized Newtonian viscosity, both of which take the same curvature.
//  That the slopes matter: the capillary flux differs from the linear one
//  by much more than the tolerance.
//--------------------------------------------------------------------------
//  The capillary velocity the term writes (CalVelocity: the output and
//  the probes) with the full curvature: on gentle slopes it is the
//  velocity of the linear curvature to O(slope^2). (A difference of K
//  across a face scaled by dn instead of 1/dn went unnoticed by every
//  other check: mutation testing, 1.1.)
namespace {
template<class Traits, class FieldT, class BCT>
std::vector<double> CapillaryVelocity(bool twoD)
{
	typedef typename Traits::Physics::Tr Gr;
	Input inp = MakeInput(tLaplace);
	NonDimensionalNumbers nd;
	nd.Build(inp, inp.Initial.SurfaceShape.TotalHeight);
	Input::I_Grid g = MakeGrid(twoD, twoD ? 18 : 28, 14, nd.ExtentScale());
	FieldT field;
	field.Build(g, FlatSubstrate(), nd.ExtentScale());
	const BoundaryCondition::tBoundaryCondition e = BoundaryCondition::Symmetry;
	BCT *bc = nullptr;
	if constexpr (std::is_same<BCT, BoundaryCondition2D>::value)
		bc = new BCT(field.GetGridPtr()->nx(), field.GetGridPtr()->ny(), e, e, e, e);
	else
		bc = new BCT(field.GetGridPtr()->nx(), e, e);
	Shapes sh = {g.Xmax, twoD ? g.Ymax : 1.0, 0.15, false};
	auto *G = field.GetGridPtr();
	typedef typename Gr::Site Site;
	for(Site s = G->template First<Site>(); s != G->template Last<Site>(); ++s)
	{
		double x, y;
		Gr::SiteXY(G, s, x, y);
		field.HH(s) = sh.H(x, y); field.SS(s) = sh.S(x, y); field.CC(s) = sh.C(x, y);
	}
	typename Traits::LaplacePressure lp;
	lp.Build(inp.Physics, G, &nd, bc);
	lp.CalVelocity(field);
	std::vector<double> u;
	if constexpr (std::is_same<BCT, BoundaryCondition2D>::value)
	{
		for(Yedge ye = G->template First<Yedge>(); ye != G->template Last<Yedge>(); ++ye)
			u.push_back(field.UU().U_LaplacePressure().x(ye));
		for(Xedge xe = G->template First<Xedge>(); xe != G->template Last<Xedge>(); ++xe)
			u.push_back(field.UU().U_LaplacePressure().y(xe));
	}
	else
		for(Node n = G->template First<Node>(); n != G->template Last<Node>(); ++n)
			u.push_back(field.UU().U_LaplacePressure().x(n));
	delete bc;
	return u;
}
double FullAgainstLinear(bool twoD)
{
	std::vector<double> lin, full;
	for(int f = 0; f < 2; ++f)
	{
		gFullCurv = (f == 1);
		std::vector<double> &u = f ? full : lin;
		u = twoD ? CapillaryVelocity<WM2D_Traits, Field_WM2D, BoundaryCondition2D>(true)
		         : CapillaryVelocity<WM1D_Traits, Field_WM1D, BoundaryCondition1D>(false);
	}
	gFullCurv = false;
	double d = 0, s = 0;
	for(size_t i = 0; i < lin.size(); ++i)
	{
		d = std::max(d, std::fabs(full[i] - lin[i]));
		s = std::max(s, std::fabs(lin[i]));
	}
	REQUIRE(s > 0);
	return d / s;
}
}

TEST_CASE("Full curvature: the capillary velocity on gentle slopes is the linear one")
{
	//  the domain stretched by 2 and by 4: slopes halved, the difference
	//  quartered (4.3e-3, 1.1e-3, 2.7e-4 in 1-D; 3.8e-3, 9.6e-4, 2.4e-4 in
	//  2-D)
	for(int twoD = 0; twoD < 2; ++twoD)
	{
		CAPTURE(twoD);
		gShrink = 0.5;
		const double a = FullAgainstLinear(twoD == 1);
		gShrink = 0.25;
		const double b = FullAgainstLinear(twoD == 1);
		gShrink = 1.0;
		CHECK(b < 5e-4);
		const double p = std::log(a / b) / std::log(2.0);
		CHECK(p > 1.9);
		CHECK(p < 2.1);
	}
}


TEST_CASE("Full curvature: Jacobian, conservative form, face fluxes, with Coriolis and with rheology")
{
	FullCurvScope fc(20.0);
	CHECK(Error1D(tLaplace) < kTol);
	CHECK(Error2D(tLaplace) < kTol);
	CHECK(Error1D(tLaplace, true) < kTol);
	CHECK(Error2D(tLaplace, true) < kTol);
	const BoundaryCondition::tBoundaryCondition edges[] = {
		BoundaryCondition::Symmetry, BoundaryCondition::Periodic, BoundaryCondition::Pinning};
	for(int twoD = 0; twoD < 2; ++twoD)
	{
		for(BoundaryCondition::tBoundaryCondition e : edges)
		{
			CAPTURE(twoD); CAPTURE((int)e);
			double agree = 1, sum = 1;
			Conservative(twoD == 1, false, e, false, agree, sum);
			CHECK(agree < 1e-13);
			Conservative(twoD == 1, false, e, true, agree, sum);
			CHECK(agree < 1e-13);
			CHECK(sum < 1e-14);
		}
		double agree = 1, share = 1;
		FaceFlux(twoD == 1, tLaplace, IB::KK, agree, share);
		CHECK(agree < 1e-13);
		CHECK(share < 1e-13);
	}
	const BoundaryCondition::tBoundaryCondition walls[] = {BoundaryCondition::Symmetry, BoundaryCondition::Pinning};
	for(double sign : {1.0, -1.0})
	{
		CoriolisScope cor(sign);
		for(BoundaryCondition::tBoundaryCondition e : walls)
		{
			CAPTURE(sign); CAPTURE((int)e);
			WithCross(e, [](WM2D_Traits::CoriolisCross &k, Field_WM2D &field, const Shapes &sh)
			{
				CHECK(JacobianError<WM2D_Grid>(k, field, sh, 1e-6) < kTol);
				CHECK(WallLeak<WM2D_Grid>(k, field, sh) < 1e-13);
				double agree = 1, share = 1;
				FaceFluxError<WM2D_Grid>(k, field, sh, agree, share);
				CHECK(agree < 1e-13);
				CHECK(share < 1e-13);
				double ag = 1, sum = 1;
				ConservativeForm<WM2D_Grid>(k, field, sh, true, ag, sum);
				CHECK(ag < 1e-13);
				CHECK(sum < 1e-14);
			});
		}
	}
	for(int fz = 0; fz < 2; ++fz)
	{
		RheoScope rs("Ellis", 2.0e3, 2.6, 0);
		ArmScope arm(fz ? 0.4e-3 / 20.0 : 0.0);
		for(BoundaryCondition::tBoundaryCondition e : walls)
		{
			CAPTURE(fz); CAPTURE((int)e);
			CHECK(RheoError<WM1D_Traits, Field_WM1D, BoundaryCondition1D>(false, e, IB::KK, 1e-6) < kTol);
			CHECK(RheoError<WM2D_Traits, Field_WM2D, BoundaryCondition2D>(true, e, IB::KK, 1e-6) < kTol);
		}
	}
}
