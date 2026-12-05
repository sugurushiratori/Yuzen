/**************************************************************************
*  Yuzen - thin liquid film flow solver (lubrication approximation)
*
*  ManufacturedSource.cpp : the source terms of the method of manufactured
*                           solutions (see the header)
*
*  Copyright 2017-2026 Suguru Shiratori, Tokyo City University
*  SPDX-License-Identifier: Apache-2.0
**************************************************************************/

#include "YuzenUtil.h"
#include "ManufacturedSource.h"
#include "CoriolisProfile.h"
#include "Rheology.h"
#include "MyMath.h"
#include <algorithm>
#include <cmath>
#include <vector>

#ifdef _DEF_YUZEN_
using namespace yuzen;
#endif
using namespace yuzen::util;

namespace
{
	void Refuse(const char *what)
	{
		Global::FatalError<<"Numerics.ManufacturedSolution: "<<what
		                  <<" would enter the equations but not the manufactured sources, so the"
		                  <<" comparison would not mean anything."<<nl;
		Global::FatalError.Abort();
	}

	//  The generated h_t + div Q and concentration residual
	using std::sin; using std::cos; using std::pow; using std::exp;
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include "ManufacturedSourceTerms.inc"

	//  The n-point Gauss-Legendre rule on [0, 1]: nodes and weights
	struct GaussLegendre
	{
		std::vector<double> x, w;
		explicit GaussLegendre(int n) : x(n), w(n)
		{
			for(int i = 0; i < n; i++)
			{
				double z = std::cos(M_PI * (i + 0.75) / (n + 0.5)), dp = 1.0;
				for(int it = 0; it < 100; it++)
				{
					double p0 = 1.0, p1 = z;
					for(int k = 2; k <= n; k++)
					{
						const double p2 = ((2.0*k - 1.0) * z * p1 - (k - 1.0) * p0) / k;
						p0 = p1;	p1 = p2;
					}
					dp = n * (z * p1 - p0) / (z*z - 1.0);
					const double dz = p1 / dp;
					z -= dz;
					if(std::fabs(dz) < 1e-16) break;
				}
				x[i] = 0.5 * (1.0 - z);
				w[i] = 1.0 / ((1.0 - z*z) * dp * dp);
			}
		}
	};
	//  The depth integral of the flux over the whole film, and the integrals
	//  from the substrate up to each height, panel by panel between them.
	//  The integrands are smooth (exponentials of cosines in s), so these
	//  are exact to rounding.
	const GaussLegendre &GLDepth() { static const GaussLegendre g(24); return g; }
	const GaussLegendre &GLPanel() { static const GaussLegendre g(6);  return g; }
}

void C_ManufacturedSource::Build(const Input &inp, const NonDimensionalNumbers &nd, bool twoD, bool concZ)
{
	const Input::I_Numerics::I_ManufacturedSolution &m = inp.Numerics.ManufacturedSolution;
	_enabled = m.Enable;
	if(!_enabled) return;
	_twoD = twoD;
	_concZ = concZ;

	const Input::I_Physics &ph = inp.Physics;
	if(ph.Source.Enable) Refuse("Physics.Source (the nozzle)");
	if(!concZ && !Math::IsZero(m.ConcStratAmplitude))
		Refuse("ConcStratAmplitude, a concentration varying through the film, in the well-mixed model,");
	if(concZ)
	{
		if(ph.Evaporation.Enable)        Refuse("Physics.Evaporation in ConcZ");
		if(ph.DisjoiningPressure.Enable) Refuse("Physics.DisjoiningPressure in ConcZ, which does not have it,");
	}

	//  The substrate is the manufactured one; a shape in [Substrate] would
	//  be added to it.
	const Input::I_Substrate &sb = inp.Substrate;
	bool flat = sb.FlatPlane.empty() && sb.MexicanHat.empty() && sb.SmoothConvex.empty();
	for(size_t i = 0; i < sb.RectBump.size(); i++)     flat = flat && Math::IsZero(sb.RectBump[i].Height)    && Math::IsZero(sb.RectBump[i].Base);
	for(size_t i = 0; i < sb.EllipseBump.size(); i++)  flat = flat && Math::IsZero(sb.EllipseBump[i].Height) && Math::IsZero(sb.EllipseBump[i].Base);
	for(size_t i = 0; i < sb.PeriodicWave.size(); i++) flat = flat && Math::IsZero(sb.PeriodicWave[i].Amplitude) && Math::IsZero(sb.PeriodicWave[i].Base);
	if(!flat) Refuse("A shape in [Substrate] (give it as SubstrateAmplitude instead)");

	const double twopi = 2.0 * Math::pi();
	MmsParams &p = _p;
	p.M  = m.Mean;  p.A = m.Amplitude;  p.w = m.Omega;
	p.kx = twopi / m.Wavelength[0];
	p.ky = twoD ? twopi / m.Wavelength[1] : 0.0;
	//  ConcZ with neither ConcAmplitude nor ConcStratAmplitude keeps the
	//  concentration it was given (Initial.Concentration).
	p.CM = (concZ && Math::IsZero(m.ConcAmplitude) && Math::IsZero(m.ConcStratAmplitude))
	       ? inp.Initial.Concentration.Value : m.ConcMean;
	p.CA = m.ConcAmplitude;  p.cw = m.ConcOmega;  p.cph = m.ConcPhase;
	p.ckx = twopi / m.ConcWavelength[0];
	p.cky = twoD ? twopi / m.ConcWavelength[1] : 0.0;
	p.CB  = concZ ? m.ConcStratAmplitude : 0.0;
	p.bw  = m.ConcStratOmega;
	p.bkx = twopi / m.ConcStratWavelength[0];
	p.bky = twoD ? twopi / m.ConcStratWavelength[1] : 0.0;
	p.SB = m.SubstrateMean;  p.SA = m.SubstrateAmplitude;
	p.skx = twopi / m.SubstrateWavelength[0];
	p.sky = twoD ? twopi / m.SubstrateWavelength[1] : 0.0;

	p.rho  = inp.Fluid.Density.Value;
	p.sig0 = inp.Fluid.SurfaceTension.BaseValue;
	p.sigc = inp.Fluid.SurfaceTension.Coef;
	p.c0s  = inp.Fluid.SurfaceTension.BaseConc;
	p.mu0  = inp.Fluid.Viscosity.BaseValue;
	p.mue  = inp.Fluid.Viscosity.Exponent;
	p.c0m  = inp.Fluid.Viscosity.BaseConc;
	p.D0   = inp.Fluid.Diffusivity.BaseValue;
	p.De   = inp.Fluid.Diffusivity.Exponent;
	p.c0D  = inp.Fluid.Diffusivity.BaseConc;

	p.g   = ph.VerticalGravity.Enable   ? ph.VerticalGravity.Acceleration       : 0.0;
	p.gx  = ph.HorizontalGravity.Enable ? ph.HorizontalGravity.Acceleration[0] : 0.0;
	p.gy  = (ph.HorizontalGravity.Enable && twoD) ? ph.HorizontalGravity.Acceleration[1] : 0.0;
	p.Om2 = ph.Centrifugal.Enable ? ph.Centrifugal.RotationRate * ph.Centrifugal.RotationRate : 0.0;
	p.ax  = ph.Centrifugal.RotationAxis.size() > 0 ? ph.Centrifugal.RotationAxis[0] : 0.0;
	//  In 1-D the strip is the line y = y0 (CentrifugalKernel): y - ay = 0
	//  there, where the Euler force of a schedule has no x component
	p.ay  = (twoD && ph.Centrifugal.RotationAxis.size() > 1) ? ph.Centrifugal.RotationAxis[1] : 0.0;
	p.dOm = 0.0;
	_spin = ph.Centrifugal.Enable;
	_schedT.clear(); _schedW.clear();
	if(ph.Centrifugal.Schedule.Present)
	{
		_schedT = ph.Centrifugal.Schedule.Times;
		_schedW = ph.Centrifugal.Schedule.Rates;
	}
	//  The frozen arm (CentrifugalKernel.h): in 1-D along +x
	p.fz  = ph.Centrifugal.Enable && ph.Centrifugal.ArmSet;
	p.r0x = p.fz ? (twoD ? ph.Centrifugal.Arm * std::cos(ph.Centrifugal.ArmDirection) : ph.Centrifugal.Arm) : 0.0;
	p.r0y = (p.fz && twoD) ? ph.Centrifugal.Arm * std::sin(ph.Centrifugal.ArmDirection) : 0.0;
	p.rheo = (int)Rheology::KindOf(inp.Fluid.Rheology.Model);
	p.rA = (p.rheo == 1) ? inp.Fluid.Rheology.HalfStress : inp.Fluid.Rheology.TimeConstant;
	p.rB = (p.rheo == 1) ? inp.Fluid.Rheology.Alpha : inp.Fluid.Rheology.PowerIndex;
	p.rC = inp.Fluid.Rheology.InfiniteViscosity;
	p.Om  = ph.Centrifugal.Enable ? ph.Centrifugal.RotationRate : 0.0;
	p.cor = ph.Centrifugal.Enable && ph.Centrifugal.Coriolis;
	p.fc  = nd.FullCurvature();

	_L0 = nd.ExtentScale();
	_H0 = nd.HeightScale();
	_T0 = nd.TimeScale();

	//  The disjoining pressure in pascals: the bracket of the dimensionless
	//  flux carries Dp grad Pi next to grad lap H, whose scale is
	//  sigma0 h0 / L0^3, so P = Dp sigma0 h0 / L0^2.
	p.P  = ph.DisjoiningPressure.Enable ? nd.Dp() * p.sig0 * _H0 / (_L0 * _L0) : 0.0;
	p.hs = inp.Initial.SurfaceShape.PrecursorRatio * _H0;
	p.pn = ph.DisjoiningPressure.ExponentN;
	p.pm = ph.DisjoiningPressure.ExponentM;

	p.cap  = ph.LaplacePressure.Enable ? 1.0 : 0.0;
	p.ms   = ph.SolutoCapillarity.Enable ? 1.0 : 0.0;
	//  ConcZ always convects and diffuses its concentration; the two
	//  switches are the well-mixed model's.
	p.conv = (concZ || ph.ConcField.EnableConvection) ? 1.0 : 0.0;
	p.diff = (concZ || ph.ConcField.EnableDiffusion) ? 1.0 : 0.0;
	//  With slip the residuals of the slip mobilities (mms_generate.py),
	//  where the model has them too (NonDimensionalNumbers: a positive length)
	p.lam  = nd.Mob().Slip() ? ph.Slip.Length : 0.0;

	_evap   = ph.Evaporation.Enable;
	_E0     = ph.Evaporation.Coef;
	_raoult = (ph.Evaporation.ConcFunc != "PowerN");
	_negpow   = (ph.Evaporation.SpatialFunc == "negPow");
	_Mr     = inp.Fluid.MolarMass.Resin / inp.Fluid.MolarMass.Solvent;
	_powN   = ph.Evaporation.PowerN;
	_concR  = ph.Evaporation.ConcR;
	_negN   = ph.Evaporation.NegPowExponent;
	_rmax   = ph.Evaporation.NegPowRmax;
	_hsEvap = p.hs;
	if(_evap && _negpow)
	{
		//  The profile is blended into a constant over the last five cells
		//  before NegPowRmax, which depends on the grid; keep the domain well
		//  inside it.
		const double rx = std::max(std::fabs(inp.Grid.Xmin), std::fabs(inp.Grid.Xmax));
		const double ry = twoD ? std::max(std::fabs(inp.Grid.Ymin), std::fabs(inp.Grid.Ymax)) : 0.0;
		if(std::sqrt(rx*rx + ry*ry) > 0.8 * _rmax) Refuse("A negPow profile reaching its blended rim");
	}
}

double C_ManufacturedSource::H(double x, double y, double t) const
{
	return _p.M + _p.A * cos(_p.kx * x - _p.w * t) * cos(_p.ky * Y(y));
}

double C_ManufacturedSource::Sub(double x, double y) const
{
	return _p.SB + _p.SA * cos(_p.skx * x) * cos(_p.sky * Y(y));
}

double C_ManufacturedSource::C(double x, double y, double t) const
{
	return _p.CM + _p.CA * cos(_p.ckx * x - _p.cw * t + _p.cph) * cos(_p.cky * Y(y));
}

//------------------------------------------------------------------
//  E = Coef f_conc(c) f_space(x, y) f_h(h), written from theory.md 3.7
//  rather than from Evaporation.cpp, so that the two are independent.
//------------------------------------------------------------------
double C_ManufacturedSource::Evap(double h, double c, double x, double y) const
{
	if(!_evap) return 0.0;
	double fc;
	if(_raoult)
	{
		const double chi = (c / _Mr) / (c / _Mr + (1.0 - c));	// mole fraction of resin
		fc = 1.0 - chi;
	}
	else fc = pow(std::max(1.0 - c - _concR, 0.0), _powN);

	double fs = 1.0;
	if(_negpow)
	{
		const double r = std::sqrt(x*x + Y(y)*Y(y));
		const double k = 0.5 * (1.0 - _negN) * (2.0 - _negN);
		fs = std::min(k * pow(1.0 - r / (_rmax * 1.001), -_negN), 10.0);
	}

	double fh = 1.0;
	if(_hsEvap > 0) fh = std::min((h - _hsEvap) / (19.0 * _hsEvap), 1.0);
	return _E0 * fc * fs * fh;
}

double C_ManufacturedSource::CZ(double x, double y, double zeta, double t) const
{
	return C(x, y, t) + _p.CB * cos(_p.bkx * x - _p.bw * t) * cos(_p.bky * Y(y)) * cos(M_PI * zeta);
}

double C_ManufacturedSource::CZFluxG(double x, double y, double zeta, double t) const
{
	if(!_enabled) return 0.0;
	const double yy = Y(y);
	const double h  = H(x, yy, t);
	const double ph = _p.kx * x - _p.w * t;
	const double hx = -_p.A * _p.kx * sin(ph) * cos(_p.ky * yy);
	const double hy = -_p.A * _p.ky * cos(ph) * sin(_p.ky * yy);
	const double sx = -_p.SA * _p.skx * sin(_p.skx * x) * cos(_p.sky * yy);
	const double sy = -_p.SA * _p.sky * cos(_p.skx * x) * sin(_p.sky * yy);
	const double c  = CZ(x, yy, zeta, t);
	const double D  = _p.D0 * exp(_p.De * (c - _p.c0D));
	const double cx = MmsCZcx(_p, x, yy, zeta, t);
	const double cy = MmsCZcy(_p, x, yy, zeta, t);
	const double cz = MmsCZcz(_p, x, yy, zeta, t);
	const double hA = zeta * hx + sx, hAy = zeta * hy + sy;
	return _p.diff * D * (cz / h - hA * (cx - hA / h * cz) - hAy * (cy - hAy / h * cz));
}

//  The parameters at time t: with a rotation schedule the rate and its
//  derivative of the moment (piecewise linear, constant after the last
//  time; at a breakpoint the derivative of the interval after it)
MmsParams C_ManufacturedSource::At(double t) const
{
	MmsParams p = _p;
	if(_schedT.empty() || !_spin) return p;
	const size_t n = _schedT.size();
	double w, dw;
	if(t >= _schedT[n-1]) { w = _schedW[n-1]; dw = 0.0; }
	else
	{
		size_t k = 0;
		while(k + 2 < n && t >= _schedT[k+1]) ++k;
		dw = (_schedW[k+1] - _schedW[k]) / (_schedT[k+1] - _schedT[k]);
		w  = _schedW[k] + dw * (t - _schedT[k]);
	}
	p.Om2 = w * w;
	p.dOm = dw;
	p.Om  = w;
	return p;
}

//  The Coriolis mobilities of the manufactured film at the rate of p
//  (CoriolisProfile.h): x = h/delta, delta = sqrt(mu0/(rho |w|)); at rest
//  x = 0 and the factors are those of no rotation (phi = psi = 1).
static MmsCor CoriolisAt(const MmsParams &p, double h)
{
	const double k = std::sqrt(p.rho * std::fabs(p.Om) / p.mu0);	// 1/delta
	const double sg = (p.Om < 0) ? -1.0 : 1.0;
	coriolis::cplx f, df, g, dg;
	coriolis::Phi(k * h, f, df);
	coriolis::Psi(k * h, g, dg);
	MmsCor m;
	m.mr  = h*h*h * f.real() / 3.0;
	m.dmr = h*h * f.real() + h*h*h * k * df.real() / 3.0;
	m.mi  = sg * h*h*h * f.imag() / 3.0;
	m.dmi = sg * (h*h * f.imag() + h*h*h * k * df.imag() / 3.0);
	m.sr  = h*h * g.real() / 2.0;
	m.dsr = h * g.real() + h*h * k * dg.real() / 2.0;
	m.si  = sg * h*h * g.imag() / 2.0;
	m.dsi = sg * (h * g.imag() + h*h * k * dg.imag() / 2.0);
	return m;
}

//  The factors of a generalized Newtonian viscosity at the point, from the
//  solver's Rheology.h in SI units (the stress scale 1 Pa: Ellis E =
//  1/tau_1/2, Carreau Wi = lambda/mu0, the viscosity uniform), at the G and
//  T of the manufactured film
static MmsRheo RheoAt(const MmsParams &p, double x, double y, double t, double h)
{
	//  (one law per thread, set again only when the parameters change: the
	//  Carreau law tabulates its starting values when set)
	static thread_local Rheology rh;
	static thread_local double key[5] = {-1, 0, 0, 0, 0};
	if(!(key[0] == p.rheo && key[1] == p.rA && key[2] == p.rB && key[3] == p.rC && key[4] == p.mu0))
	{
		if(p.rheo == 1) rh.SetEllis(1.0 / p.rA, p.rB);
		else            rh.SetCarreau(p.rA / p.mu0, p.rB, p.rC / p.mu0);
		key[0] = p.rheo; key[1] = p.rA; key[2] = p.rB; key[3] = p.rC; key[4] = p.mu0;
	}
	const bool arm = p.fz;
	const double G[2] = {p.fc ? (arm ? MmsRheoGxArmFull(p, x, y, t) : MmsRheoGxFull(p, x, y, t))
	                          : (arm ? MmsRheoGxArm(p, x, y, t) : MmsRheoGx(p, x, y, t)),
	                     p.fc ? (arm ? MmsRheoGyArmFull(p, x, y, t) : MmsRheoGyFull(p, x, y, t))
	                          : (arm ? MmsRheoGyArm(p, x, y, t) : MmsRheoGy(p, x, y, t))};
	const double T[2] = {MmsRheoTx(p, x, y, t), MmsRheoTy(p, x, y, t)};
	typedef Dual<double, 4> D;
	D u[2] = {D::Var(h * G[0], 0), D::Var(h * G[1], 1)};
	D Tv[2] = {D::Var(T[0], 2), D::Var(T[1], 3)};
	D I1, I2;
	rh.Integrals(Tv, u, 2, 1.0, I1, I2);
	MmsRheo m;
	m.fG = 3.0 * I2.v; m.fT = 2.0 * I1.v;
	m.fG_h  = 3.0 * (I2.d[0] * G[0] + I2.d[1] * G[1]);
	m.fG_Gx = 3.0 * I2.d[0] * h;  m.fG_Gy = 3.0 * I2.d[1] * h;
	m.fG_Tx = 3.0 * I2.d[2];      m.fG_Ty = 3.0 * I2.d[3];
	m.fT_h  = 2.0 * (I1.d[0] * G[0] + I1.d[1] * G[1]);
	m.fT_Gx = 2.0 * I1.d[0] * h;  m.fT_Gy = 2.0 * I1.d[1] * h;
	m.fT_Tx = 2.0 * I1.d[2];      m.fT_Ty = 2.0 * I1.d[3];
	return m;
}

//  The residuals with the full curvature (the *Full functions of
//  mms_generate.py), without the evaporation
static double HeightFull(const MmsParams &p, double x, double y, double t, double h)
{
	if(p.rheo)
	{
		const MmsRheo m = RheoAt(p, x, y, t, h);
		return p.fz ? MmsHeightResidualArmRheoFull(p, x, y, t, m) : MmsHeightResidualRheoFull(p, x, y, t, m);
	}
	if(p.cor)
	{
		const MmsCor m = CoriolisAt(p, h);
		return p.fz ? MmsHeightResidualArmCorFull(p, x, y, t, m) : MmsHeightResidualCorFull(p, x, y, t, m);
	}
	if(p.fz) return p.lam > 0 ? MmsHeightResidualArmSlipFull(p, x, y, t) : MmsHeightResidualArmFull(p, x, y, t);
	return p.lam > 0 ? MmsHeightResidualSlipFull(p, x, y, t) : MmsHeightResidualFull(p, x, y, t);
}
static double ConcFull(const MmsParams &p, double x, double y, double t, double h)
{
	if(p.rheo)
	{
		const MmsRheo m = RheoAt(p, x, y, t, h);
		return p.fz ? MmsConcResidualArmRheoFull(p, x, y, t, m) : MmsConcResidualRheoFull(p, x, y, t, m);
	}
	if(p.cor)
	{
		const MmsCor m = CoriolisAt(p, h);
		return p.fz ? MmsConcResidualArmCorFull(p, x, y, t, m) : MmsConcResidualCorFull(p, x, y, t, m);
	}
	if(p.fz) return p.lam > 0 ? MmsConcResidualArmSlipFull(p, x, y, t) : MmsConcResidualArmFull(p, x, y, t);
	return p.lam > 0 ? MmsConcResidualSlipFull(p, x, y, t) : MmsConcResidualFull(p, x, y, t);
}

//  The ConcZ integrands, with the arm frozen or not
static double CZKx(const MmsParams &p, double x, double y, double s, double t)
{ return p.fz ? MmsCZKxArm(p, x, y, s, t) : MmsCZKx(p, x, y, s, t); }
static double CZKy(const MmsParams &p, double x, double y, double s, double t)
{ return p.fz ? MmsCZKyArm(p, x, y, s, t) : MmsCZKy(p, x, y, s, t); }
static double CZDv(const MmsParams &p, double x, double y, double s, double t)
{ return p.fz ? MmsCZDvArm(p, x, y, s, t) : MmsCZDv(p, x, y, s, t); }

double C_ManufacturedSource::S(double x, double y, double t) const
{
	if(!_enabled) return 0.0;
	const double yy = Y(y);
	const MmsParams p = At(t);
	if(_concZ)
	{
		//  h_t + int_0^1 (1 - s) div(h K(s)) ds (mms_generate.py, build_cz)
		const GaussLegendre &g = GLDepth();
		double q = 0.0;
		for(size_t i = 0; i < g.x.size(); i++)
			q += g.w[i] * (1.0 - g.x[i]) * CZDv(p, x, yy, g.x[i], t);
		return MmsCZHt(p, x, yy, t) + q;
	}
	if(p.fc) return HeightFull(p, x, yy, t, H(x, yy, t)) + Evap(H(x, yy, t), C(x, yy, t), x, yy);
	if(p.rheo)
	{
		const MmsRheo m = RheoAt(p, x, yy, t, H(x, yy, t));
		return (p.fz ? MmsHeightResidualArmRheo(p, x, yy, t, m) : MmsHeightResidualRheo(p, x, yy, t, m))
		       + Evap(H(x, yy, t), C(x, yy, t), x, yy);
	}
	if(p.cor)
	{
		const MmsCor m = CoriolisAt(p, H(x, yy, t));
		return (p.fz ? MmsHeightResidualArmCor(p, x, yy, t, m) : MmsHeightResidualCor(p, x, yy, t, m))
		       + Evap(H(x, yy, t), C(x, yy, t), x, yy);
	}
	if(p.fz)
		return (p.lam > 0 ? MmsHeightResidualArmSlip(p, x, yy, t) : MmsHeightResidualArm(p, x, yy, t))
		       + Evap(H(x, yy, t), C(x, yy, t), x, yy);
	if(p.lam > 0) return MmsHeightResidualSlip(p, x, yy, t) + Evap(H(x, yy, t), C(x, yy, t), x, yy);
	return MmsHeightResidual(p, x, yy, t) + Evap(H(x, yy, t), C(x, yy, t), x, yy);
}
double C_ManufacturedSource::SC(double x, double y, double t) const
{
	if(!_enabled) return 0.0;
	const double yy = Y(y);
	const MmsParams p = At(t);
	const double h = H(x, yy, t), c = C(x, yy, t);
	if(p.fc) return ConcFull(p, x, yy, t, h) - Evap(h, c, x, yy) * c / h;
	if(p.rheo)
	{
		const MmsRheo m = RheoAt(p, x, yy, t, h);
		return (p.fz ? MmsConcResidualArmRheo(p, x, yy, t, m) : MmsConcResidualRheo(p, x, yy, t, m))
		       - Evap(h, c, x, yy) * c / h;
	}
	if(p.cor)
	{
		const MmsCor m = CoriolisAt(p, h);
		return (p.fz ? MmsConcResidualArmCor(p, x, yy, t, m) : MmsConcResidualCor(p, x, yy, t, m))
		       - Evap(h, c, x, yy) * c / h;
	}
	if(p.fz)
		return (p.lam > 0 ? MmsConcResidualArmSlip(p, x, yy, t) : MmsConcResidualArm(p, x, yy, t))
		       - Evap(h, c, x, yy) * c / h;
	if(p.lam > 0) return MmsConcResidualSlip(p, x, yy, t) - Evap(h, c, x, yy) * c / h;
	return MmsConcResidual(p, x, yy, t) - Evap(h, c, x, yy) * c / h;
}

void C_ManufacturedSource::SCZColumn(double x, double y, double t, const double *zeta, int n, double *out) const
{
	if(!_enabled) { for(int k = 0; k < n; k++) out[k] = 0.0; return; }
	const double yy = Y(y);
	const MmsParams p = At(t);
	const double h = H(x, yy, t), ht = MmsCZHt(p, x, yy, t);
	const GaussLegendre &g = GLPanel();
	//  From the substrate up: u = int_0^zeta Kx, v = int_0^zeta Ky, and
	//  int_0^zeta (zeta - s) Dv(s) ds = zeta F0 - F1 with F0 = int Dv and
	//  F1 = int s Dv, so that Omega = -(zeta F0 - F1 + zeta h_t) / h.
	double u = 0, v = 0, F0 = 0, F1 = 0, z0 = 0;
	for(int k = 0; k < n; k++)
	{
		const double z1 = zeta[k], dz = z1 - z0;
		for(size_t i = 0; i < g.x.size(); i++)
		{
			const double s = z0 + dz * g.x[i], w = dz * g.w[i];
			const double dv = CZDv(p, x, yy, s, t);
			u  += w * CZKx(p, x, yy, s, t);
			v  += w * CZKy(p, x, yy, s, t);
			F0 += w * dv;
			F1 += w * s * dv;
		}
		z0 = z1;
		const double Om = -(z1 * F0 - F1 + z1 * ht) / h;
		out[k] = MmsCZLocal(p, x, yy, z1, t) + u * MmsCZcx(p, x, yy, z1, t)
		       + v * MmsCZcy(p, x, yy, z1, t) + (Om + z1 * ht / h) * MmsCZcz(p, x, yy, z1, t);
	}
}
