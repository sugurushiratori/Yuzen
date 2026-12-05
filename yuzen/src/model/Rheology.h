/**************************************************************************
*  Yuzen - thin liquid film flow solver (lubrication approximation)
*
*  Rheology.h : a generalized Newtonian viscosity ([Fluid.Rheology]) and
*               the factors it puts on the fluxes of the film
*
*  In the lubrication approximation the shear stress across the film is
*  linear, tau(zeta) = T + G zeta (zeta = h - z the depth below the
*  surface, G the forcing -- body forces and the gradient of the pressure
*  -- and T the surface stress, all vectors in the plane), and a
*  generalized Newtonian liquid shears at gdot = phi(|tau|) tau. The flux
*  is then exactly
*
*      Q = int_0^h zeta phi(|tau|) tau dzeta = K2 G + K1 T,
*      K2 = int_0^h zeta^2 phi dzeta,   K1 = int_0^h zeta phi dzeta,
*
*  so each term keeps its own flux and only its mobility changes, by the
*  same factor for every forcing:
*
*      f_G = 3 mu0 K2 / h^3 = 3 int_0^1 x^2 g(|T + u x|) dx,
*      f_T = 2 mu0 K1 / h^2 = 2 int_0^1 x   g(|T + u x|) dx,
*
*  u = h G, g = mu0 phi the fluidity relative to the zero-shear viscosity
*  mu0(c) (1 for the Newtonian liquid). Dimensionless, with the stress scale
*  tau0 = mu0 L0/(h0 T0) of Yuzen's flux (theory.md):
*
*      Ellis:   g = 1 + (E s)^(alpha - 1),         E = tau0 / tau_1/2;
*      Carreau: g = 1/m(gdot), s = mu0hat m(gdot) gdot,
*               m = beta + (1 - beta)(1 + (Wi gdot)^2)^((n - 1)/2),
*               Wi = lambda L0/(h0 T0), beta = mu_inf/mu0,
*
*  s = |tau| dimensionless, mu0hat = mu0(c)/mu0(BaseConc).
*
*  The integrals are by Gauss-Legendre quadrature (kNodes on each piece),
*  split where |tau| is smallest (where it passes through zero in 1-D, the
*  kink of the Ellis fluidity), and are templates on the number type, so
*  that the derivatives the Jacobian needs come exactly from the same
*  quadrature through the dual numbers below (the split point moving with
*  them).
*
*  Copyright 2017-2026 Suguru Shiratori, Tokyo City University
*  SPDX-License-Identifier: Apache-2.0
**************************************************************************/

#ifndef YUZEN_RHEOLOGY_H
#define YUZEN_RHEOLOGY_H

#include <cmath>
#include <string>

namespace yuzen {

//--------------------------------------------------------------------------
//  Forward-mode dual numbers with N derivative components; V may itself be
//  a dual, for second derivatives.
//--------------------------------------------------------------------------
template<class V, int N>
struct Dual
{
	V v;
	V d[N];
	Dual() : v(0) { for(int i = 0; i < N; ++i) d[i] = V(0); }
	Dual(double c) : v(c) { for(int i = 0; i < N; ++i) d[i] = V(0); }	// NOLINT: implicit on purpose
	static Dual Var(const V &val, int k) { Dual r; r.v = val; r.d[k] = V(1); return r; }
};

//  (in yuzen, where argument-dependent lookup finds them for Dual)
template<class V, int N> Dual<V, N> operator+(const Dual<V, N> &a, const Dual<V, N> &b)
{ Dual<V, N> r; r.v = a.v + b.v; for(int i = 0; i < N; ++i) r.d[i] = a.d[i] + b.d[i]; return r; }
template<class V, int N> Dual<V, N> operator-(const Dual<V, N> &a, const Dual<V, N> &b)
{ Dual<V, N> r; r.v = a.v - b.v; for(int i = 0; i < N; ++i) r.d[i] = a.d[i] - b.d[i]; return r; }
template<class V, int N> Dual<V, N> operator-(const Dual<V, N> &a)
{ Dual<V, N> r; r.v = -a.v; for(int i = 0; i < N; ++i) r.d[i] = -a.d[i]; return r; }
template<class V, int N> Dual<V, N> operator*(const Dual<V, N> &a, const Dual<V, N> &b)
{ Dual<V, N> r; r.v = a.v * b.v; for(int i = 0; i < N; ++i) r.d[i] = a.d[i] * b.v + a.v * b.d[i]; return r; }
template<class V, int N> Dual<V, N> operator/(const Dual<V, N> &a, const Dual<V, N> &b)
{
	Dual<V, N> r; r.v = a.v / b.v;
	for(int i = 0; i < N; ++i) r.d[i] = (a.d[i] - r.v * b.d[i]) / b.v;
	return r;
}
template<class V, int N> Dual<V, N> operator+(const Dual<V, N> &a, double b) { return a + Dual<V, N>(b); }
template<class V, int N> Dual<V, N> operator+(double a, const Dual<V, N> &b) { return Dual<V, N>(a) + b; }
template<class V, int N> Dual<V, N> operator-(const Dual<V, N> &a, double b) { return a - Dual<V, N>(b); }
template<class V, int N> Dual<V, N> operator-(double a, const Dual<V, N> &b) { return Dual<V, N>(a) - b; }
template<class V, int N> Dual<V, N> operator*(const Dual<V, N> &a, double b)
{ Dual<V, N> r; r.v = a.v * b; for(int i = 0; i < N; ++i) r.d[i] = a.d[i] * b; return r; }
template<class V, int N> Dual<V, N> operator*(double a, const Dual<V, N> &b) { return b * a; }
template<class V, int N> Dual<V, N> operator/(const Dual<V, N> &a, double b) { return a * (1.0 / b); }
template<class V, int N> Dual<V, N> operator/(double a, const Dual<V, N> &b) { return Dual<V, N>(a) / b; }


namespace rheo {

inline double Val(double x) { return x; }
template<class V, int N> double Val(const Dual<V, N> &x) { return Val(x.v); }

inline double Sqrt(double x) { return std::sqrt(x); }
//  sqrt, with the derivative 0 at 0 (|tau| = 0: a point where the flux is
//  not differentiable, met only by a film at rest)
template<class V, int N> Dual<V, N> Sqrt(const Dual<V, N> &a)
{
	Dual<V, N> r; r.v = Sqrt(a.v);
	const bool zero = !(Val(a.v) > 0);
	for(int i = 0; i < N; ++i) r.d[i] = zero ? V(0) : a.d[i] / (2.0 * r.v);
	return r;
}
inline double Pow(double x, double p) { return std::pow(x, p); }
//  x^p for x >= 0, the derivative 0 at x = 0
template<class V, int N> Dual<V, N> Pow(const Dual<V, N> &a, double p)
{
	Dual<V, N> r; r.v = Pow(a.v, p);
	const bool zero = !(Val(a.v) > 0);
	if(zero) { for(int i = 0; i < N; ++i) r.d[i] = V(0); return r; }
	const V dp = p * Pow(a.v, p - 1.0);
	for(int i = 0; i < N; ++i) r.d[i] = dp * a.d[i];
	return r;
}

//  Gauss-Legendre nodes and weights on [0, 1]
template<int M>
struct GaussLegendre01
{
	double x[M], w[M];
	GaussLegendre01()
	{
		const double pi = 3.14159265358979323846;
		for(int i = 0; i < M; ++i)
		{
			double z = std::cos(pi * (i + 0.75) / (M + 0.5)), dp = 1;
			for(int it = 0; it < 100; ++it)
			{
				double p0 = 1, p1 = 0;
				for(int j = 1; j <= M; ++j) { const double p2 = p1; p1 = p0; p0 = ((2.0*j - 1.0)*z*p1 - (j - 1.0)*p2) / j; }
				dp = M * (z*p0 - p1) / (z*z - 1.0);
				const double dz = p0 / dp;
				z -= dz;
				if(std::fabs(dz) < 1e-16) break;
			}
			x[i] = 0.5 * (1.0 - z);
			w[i] = 1.0 / ((1.0 - z*z) * dp * dp);	// (2/((1-z^2) P'^2)) / 2
		}
	}
};

}	// namespace rheo

class Rheology
{
public:
	enum Kind { Newtonian = 0, Ellis = 1, Carreau = 2 };
	enum { kNodes = 12 };

	Rheology() {}

	static Kind KindOf(const std::string &s)
	{ return s == "Ellis" ? Ellis : (s == "Carreau" ? Carreau : Newtonian); }

	/** @brief Ellis: E = tau0 / tau_1/2 and alpha. */
	void SetEllis(double E, double alpha) { _kind = Ellis; _E = E; _alpha = alpha; }
	/** @brief Carreau: Wi = lambda L0/(h0 T0), n, beta = mu_inf / mu0. */
	void SetCarreau(double Wi, double n, double beta) { _kind = Carreau; _Wi = Wi; _n = n; _beta = beta; }

	Kind Model() const { return _kind; }
	bool On() const { return _kind != Newtonian; }
	double EllisE() const { return _E; }
	double Alpha() const { return _alpha; }
	double Wi() const { return _Wi; }
	double PowerN() const { return _n; }
	double Beta() const { return _beta; }

	/**
	 * @brief The fluidity g = mu0(c) phi relative to the zero-shear
	 *        viscosity at the dimensionless stress magnitude s, mu0hat =
	 *        mu0(c)/mu0(BaseConc) (Carreau only).
	 */
	template<class S>
	S Fluidity(const S &s, double mu0hat) const
	{
		using namespace rheo;
		if(_kind == Ellis) return 1.0 + Pow(_E * s, _alpha - 1.0);
		if(_kind == Carreau)
		{
			const S y = s / mu0hat;		// the Newtonian shear rate
			const S gd = ShearRate(y);
			return 1.0 / M(gd);
		}
		return S(1.0);
	}

	/**
	 * @brief The integrals I1 = int_0^1 x g dx and I2 = int_0^1 x^2 g dx
	 *        of g(|T + u x|) (f_T = 2 I1, f_G = 3 I2), T and u vectors of
	 *        dim components.
	 */
	template<class S>
	void Integrals(const S T[2], const S u[2], int dim, double mu0hat, S &I1, S &I2) const
	{
		using namespace rheo;
		I1 = S(0.0); I2 = S(0.0);
		if(!On()) { I1 = S(0.5); I2 = S(1.0/3.0); return; }
		//  The split where |T + u x| is smallest
		S uu = u[0]*u[0], tu = T[0]*u[0];
		if(dim > 1) { uu = uu + u[1]*u[1]; tu = tu + T[1]*u[1]; }
		S xs(0.0);
		bool split = false;
		if(Val(uu) > 0)
		{
			xs = -tu / uu;
			split = Val(xs) > 1e-12 && Val(xs) < 1.0 - 1e-12;
		}
		if(split)
		{
			Piece(T, u, dim, mu0hat, S(0.0), xs, I1, I2);
			Piece(T, u, dim, mu0hat, xs, S(1.0), I1, I2);
		}
		else Piece(T, u, dim, mu0hat, S(0.0), S(1.0), I1, I2);
	}

private:
	Kind _kind = Newtonian;
	double _E = 0, _alpha = 2;
	double _Wi = 0, _n = 1, _beta = 0;

	static const rheo::GaussLegendre01<kNodes> &GL() { static const rheo::GaussLegendre01<kNodes> g; return g; }

	template<class S>
	void Piece(const S T[2], const S u[2], int dim, double mu0hat, const S &a, const S &b, S &I1, S &I2) const
	{
		using namespace rheo;
		const rheo::GaussLegendre01<kNodes> &g = GL();
		const S L = b - a;
		S s1(0.0), s2(0.0);
		for(int i = 0; i < kNodes; ++i)
		{
			const S x = a + L * g.x[i];
			const S t0 = T[0] + u[0] * x;
			S ss = t0 * t0;
			if(dim > 1) { const S t1 = T[1] + u[1] * x; ss = ss + t1 * t1; }
			const S f = Fluidity(Sqrt(ss), mu0hat);
			s1 = s1 + (g.w[i] * x) * f;
			s2 = s2 + (g.w[i] * x) * (x * f);
		}
		I1 = I1 + L * s1;
		I2 = I2 + L * s2;
	}

	//  Carreau: m(gdot), and the shear rate of the Newtonian rate y
	template<class S>
	S M(const S &gd) const
	{
		using namespace rheo;
		const S w = _Wi * gd;
		return _beta + (1.0 - _beta) * Pow(1.0 + w*w, 0.5*(_n - 1.0));
	}
	template<class S>
	S dM(const S &gd) const
	{
		using namespace rheo;
		const S w = _Wi * gd;
		return (1.0 - _beta) * (_n - 1.0) * (_Wi * w) * Pow(1.0 + w*w, 0.5*(_n - 3.0));
	}
	double Solve(double y) const
	{
		//  m(gd) gd = y, increasing in gd for n > 0: Newton in t = ln gd,
		//  kept inside a bracket
		if(!(y > 0)) return 0.0;
		double lo = 0, hi = 0;
		{
			//  m >= min(1, beta + (1 - beta) ...) : bracket by doubling
			double g = y;
			while(M(g) * g < y) { lo = g; g *= 2.0; }
			hi = g;
			if(lo == 0) { lo = 0.5 * hi; while(lo > 0 && M(lo) * lo > y) { hi = lo; lo *= 0.5; } }
		}
		double gd = 0.5 * (lo + hi);
		for(int it = 0; it < 200; ++it)
		{
			const double P = M(gd) * gd - y;
			if(P > 0) hi = gd; else lo = gd;
			const double dP = M(gd) + dM(gd) * gd;
			double nx = gd - P / dP;
			if(!(nx > lo && nx < hi)) nx = 0.5 * (lo + hi);
			if(std::fabs(nx - gd) <= 1e-15 * gd) { gd = nx; break; }
			gd = nx;
		}
		return gd;
	}
	//  The shear rate as a function of the number type: the converged
	//  value, then two Newton steps in S (exact first and second
	//  derivatives by the implicit function)
	template<class S>
	S ShearRate(const S &y) const
	{
		using namespace rheo;
		S gd(Solve(Val(y)));
		for(int k = 0; k < 2; ++k)
			gd = gd - (M(gd) * gd - y) / (M(gd) + dM(gd) * gd);
		return gd;
	}
};

}	// namespace yuzen

#endif // YUZEN_RHEOLOGY_H
