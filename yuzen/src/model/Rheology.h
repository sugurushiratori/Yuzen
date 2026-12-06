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
*  kink of the Ellis fluidity), the nodes of each piece graded toward that
*  end, x = end +- L xi^2: there the fluidity of Ellis has its kink and
*  that of Carreau its knees (tools/rheology_quadrature.py: within 1.1e-4
*  of the integrals at worst, against 1.1e-3 with the nodes ungraded). The derivatives the Jacobian needs are
*  those of the same quadrature, the split point moving with u: written
*  out to first and second order (Integrals1, Integrals2), or through the
*  dual numbers below (Integrals is a template on the number type). At each
*  node the law is evaluated once, with its derivatives in q = |tau|^2
*  (Coefs, CoefsN): Ellis by one pow; Carreau by inverting s = mu0hat
*  m(gd) gd, in squared variables, from a starting value tabulated against
*  the bits of (Wi s/mu0hat)^2 with Newton steps, one pow a step (usually
*  one), the nodes of a piece stage by stage; the derivatives from the
*  implicit function.
*
*  Copyright 2017-2026 Suguru Shiratori, Tokyo City University
*  SPDX-License-Identifier: Apache-2.0
**************************************************************************/

#ifndef YUZEN_RHEOLOGY_H
#define YUZEN_RHEOLOGY_H

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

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

//  Gauss-Legendre nodes and weights on [0, 1], and the same graded toward
//  0 by x = xi^2: the nodes z = xi^2 (1 - z, graded toward 1), the weights
//  2 xi w
template<int M>
struct GaussLegendre01
{
	double x[M], w[M], z[M], oz[M], wz[M];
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
		for(int i = 0; i < M; ++i)
		{
			this->z[i] = x[i] * x[i];
			oz[i] = 1.0 - this->z[i];
			wz[i] = 2.0 * x[i] * w[i];
		}
	}
};

//  f(a) for a function f of one variable, given its value and derivatives
//  c[0], c[1], ... at the value of a: the chain rule order by order, so
//  that a dual of any depth needs f evaluated only once (c[k] up to the
//  depth of a)
inline double Apply(double, const double *c) { return c[0]; }
template<class V, int N> Dual<V, N> Apply(const Dual<V, N> &a, const double *c)
{
	Dual<V, N> r;
	r.v = Apply(a.v, c);
	const V fp = Apply(a.v, c + 1);
	for(int i = 0; i < N; ++i) r.d[i] = fp * a.d[i];
	return r;
}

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
	void SetEllis(double E, double alpha) { _kind = Ellis; _E = E; _alpha = alpha; _E2 = E*E; _pE = 0.5*(alpha - 1.0); }
	/** @brief Carreau: Wi = lambda L0/(h0 T0), n, beta = mu_inf / mu0. */
	void SetCarreau(double Wi, double n, double beta) { _kind = Carreau; _Wi = Wi; _n = n; _beta = beta; Tabulate(); }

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
			//  A dual of depth 2: through phi(q) and its derivatives by q
			//  (FluidityQ, one inversion), q = s^2; a dual of depth 1 or a
			//  plain number, CarreauG
			if constexpr ((int)Order<S>::value == 2) return FluidityQ(s * s, mu0hat);
			const S y = s / mu0hat;		// the Newtonian shear rate
			return CarreauG(y);
		}
		return S(1.0);
	}

	/**
	 * @brief The fluidity as a function of q = s^2, the squared stress
	 *        magnitude: Fluidity(sqrt(q)), with the derivatives a dual
	 *        number carries from one evaluation of the law (one pow for
	 *        Ellis, one inversion for Carreau) and the chain rule (Apply).
	 */
	double FluidityQ(double q, double mu0hat) const
	{
		//  Ellis: 1 + (E^2 q)^((alpha - 1)/2), the value Coefs gives
		if(_kind == Ellis) return 1.0 + std::pow(_E2 * q, _pE);
		if(_kind == Carreau) { double c[3]; CarreauN(&q, 1, mu0hat, &c, 0); return c[0]; }
		return 1.0;
	}
	template<class V, int N>
	Dual<V, N> FluidityQ(const Dual<V, N> &q, double mu0hat) const
	{
		using namespace rheo;
		typedef Dual<V, N> S;
		if((int)Order<S>::value > 2) return Fluidity(Sqrt(q), mu0hat);
		double c[3];
		Coefs(Val(q), mu0hat, c);
		return Apply(q, c);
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
		//  the nodes graded toward the end where |T + u x| is smallest
		if(split)
		{
			Piece(T, u, dim, mu0hat, S(0.0), xs, true, I1, I2);
			Piece(T, u, dim, mu0hat, xs, S(1.0), false, I1, I2);
		}
		else Piece(T, u, dim, mu0hat, S(0.0), S(1.0), Val(uu) > 0 && Val(xs) >= 1.0 - 1e-12, I1, I2);
	}

	/** @brief Integrals for plain numbers: the values of Integrals1, by the same arithmetic. */
	void Integrals(const double T[2], const double u[2], int dim, double mu0hat, double &I1, double &I2) const
	{
		double I[2], dI[2][2];
		IntegralsU<0>(T, u, dim, mu0hat, I, dI, nullptr);
		I1 = I[0]; I2 = I[1];
	}

	/**
	 * @brief The integrals of Integrals (I[0] = I1, I[1] = I2), their values
	 *        those of Integrals<double> to the bit, with their derivatives
	 *        by u at T fixed, dI[k][j] = dI_k/du_j: those of the same
	 *        quadrature with the split point moving with u (Integrals takes
	 *        them through dual numbers), written out.
	 */
	void Integrals1(const double T[2], const double u[2], int dim, double mu0hat,
	                double I[2], double dI[2][2]) const
	{ IntegralsU<1>(T, u, dim, mu0hat, I, dI, nullptr); }
	/**
	 * @brief Integrals1 (the same values to the bit) and the second
	 *        derivatives, hI[k] = (d2/du0^2, d2/du0du1, d2/du1^2) of I_k.
	 */
	void Integrals2(const double T[2], const double u[2], int dim, double mu0hat,
	                double I[2], double dI[2][2], double hI[2][3]) const
	{ IntegralsU<2>(T, u, dim, mu0hat, I, dI, hI); }

private:
	Kind _kind = Newtonian;
	double _E = 0, _alpha = 2, _E2 = 0, _pE = 0.5;
	double _Wi = 0, _n = 1, _beta = 0;
	//  Carreau: rho = W/Y^2 (Y = Wi y, W = Z^2 = (Wi gdot)^2) and its slope by
	//  t, from the right and from the left, at t = kE0 + j/kPer, t the
	//  coordinate the bits of Y^2 give: Y^2 = 2^E (1 + f), f in [0, 1),
	//  t = E + f (Tabulate)
	enum { kPer = 32, kE0 = -30, kE1 = 116, kTab = (kE1 - kE0)*kPer + 1 };
	std::vector<double> _tabP, _tabSR, _tabSL;
	//  (1 + W)^e by its binomial series below kWs, to rounding (the next term
	//  below 1e-22 there): the shear rates of the Newtonian plateau
	enum { kPJ = 8 };
	static constexpr double kWs = 1.0 / 1024.0;
	double _pc[kPJ + 1] = {1, 0, 0, 0, 0, 0, 0, 0, 0};
	double PowW(double w, double e) const
	{
		if(1.0 + w == 1.0) return 1.0;
		if(w < kWs)
		{
			double s = _pc[kPJ];
			for(int j = kPJ - 1; j >= 0; --j) s = s * w + _pc[j];
			return s;
		}
		return std::pow(1.0 + w, e);
	}

	static const rheo::GaussLegendre01<kNodes> &GL() { static const rheo::GaussLegendre01<kNodes> g; return g; }

	//  Integrals1 (Second false) and Integrals2. Per node: the fluidity and
	//  its derivatives in q = |T + u x|^2 from one evaluation of the law
	//  (Coefs); F = x^k phi, and its derivatives by x and u through q. The
	//  pieces are [0, x_s] and [x_s, 1] with the split, [0, 1] without; the
	//  derivatives with the ends fixed, then those by the moving end x_s =
	//  -T.u/u.u by the chain rule: dQ/du = Q_u + Q_s s_j, d2Q/du_i du_j =
	//  Q_uiuj + Q_sui s_j + Q_suj s_i + Q_ss s_i s_j + Q_s s_ij. The values
	//  are formed as Piece<double> forms them, operation for operation.
	template<int Ord>
	void IntegralsU(const double T[2], const double u[2], int dim, double mu0hat,
	                double I[2], double dI[2][2], double hI[2][3]) const
	{
		I[0] = I[1] = 0; dI[0][0] = dI[0][1] = dI[1][0] = dI[1][1] = 0;
		const bool Second = (Ord > 1);
		if(Second) for(int k = 0; k < 2; ++k) hI[k][0] = hI[k][1] = hI[k][2] = 0;
		if(!On()) { I[0] = 0.5; I[1] = 1.0/3.0; return; }
		const bool two = dim > 1;
		const double u0 = u[0], u1 = two ? u[1] : 0.0;
		const double T0 = T[0], T1 = two ? T[1] : 0.0;
		double uu = u0*u0, tu = T0*u0;
		if(two) { uu = uu + u1*u1; tu = tu + T1*u1; }
		double xs = 0;
		bool split = false;
		if(uu > 0)
		{
			xs = -tu / uu;
			split = xs > 1e-12 && xs < 1.0 - 1e-12;
		}
		//  the derivatives by x_s at fixed u: Q_s, Q_su_j, Q_ss
		double Qs[2] = {0, 0}, Qsu[2][2] = {{0, 0}, {0, 0}}, Qss[2] = {0, 0};
		const rheo::GaussLegendre01<kNodes> &g = GL();
		const int np = split ? 2 : 1;
		for(int pc = 0; pc < np; ++pc)
		{
			const double a = (split && pc == 1) ? xs : 0.0;
			const double b = (split && pc == 0) ? xs : 1.0;
			const double L = b - a;
			//  the nodes graded toward the end of the smallest stress (as
			//  Integrals): x = a + L p
			const bool towardB = split ? (pc == 0) : (uu > 0 && xs >= 1.0 - 1e-12);
			const double *gp = towardB ? g.oz : g.z;
			double s1 = 0, s2 = 0;				// sum w F (as Piece<double>)
			double d1[2] = {0, 0}, d2[2] = {0, 0};		// sum w F_u
			double x1 = 0, x2 = 0;				// sum w e F_x
			double f1 = 0, f2 = 0;				// sum w F
			double h1[3] = {0, 0, 0}, h2[3] = {0, 0, 0};	// sum w F_uu
			double y1[2] = {0, 0}, y2[2] = {0, 0};		// sum w e F_xu
			double z1 = 0, z2 = 0;				// sum w e^2 F_xx
			//  the nodes, then the law at all of them (CoefsN), then the sums
			double xa[kNodes], t0a[kNodes], t1a[kNodes], ssa[kNodes], ca[kNodes][3];
			for(int i = 0; i < kNodes; ++i)
			{
				const double x = a + L * gp[i];
				const double t0 = T0 + u0 * x;
				double ss = t0 * t0;
				double t1 = 0;
				if(two) { t1 = T1 + u1 * x; ss = ss + t1 * t1; }
				xa[i] = x; t0a[i] = t0; t1a[i] = t1; ssa[i] = ss;
			}
			CoefsN(ssa, kNodes, mu0hat, ca, Ord);
			for(int i = 0; i < kNodes; ++i)
			{
				const double w = g.wz[i];
				const double x = xa[i], t0 = t0a[i], t1 = t1a[i];
				const double *c = ca[i];
				const double f = c[0];
				const double wx = w * x;
				s1 = s1 + wx * f;
				s2 = s2 + wx * (x * f);
				if(Ord == 0) continue;
				//  dq/du_j = 2 t_j x: w F_u = w x^k phi' 2 t_j x
				const double p1 = wx * c[1] * 2.0 * x;
				d1[0] += p1 * t0; d1[1] += p1 * t1;
				d2[0] += p1 * x * t0; d2[1] += p1 * x * t1;
				//  the moving end's share of a node, dx/dx_s: p on [0, x_s],
				//  1 - p on [x_s, 1]
				const double e = (pc == 0) ? gp[i] : 1.0 - gp[i];
				const double qx = 2.0*(t0*u0 + t1*u1);
				if(split)
				{
					f1 += wx * f;  f2 += wx * x * f;
					//  F_x = k x^(k-1) phi + x^k phi' q_x
					x1 += w * e * (f + x * c[1] * qx);
					x2 += w * e * (2.0 * x * f + x * x * c[1] * qx);
				}
				if(Second)
				{
					const double qu[2] = {2.0*t0*x, 2.0*t1*x};
					const double quu = 2.0*x*x;
					//  F_uu = x^k (phi'' q_ui q_uj + phi' 2 x^2 delta_ij)
					const double fu[3] = {c[2]*qu[0]*qu[0] + c[1]*quu, c[2]*qu[0]*qu[1], c[2]*qu[1]*qu[1] + c[1]*quu};
					for(int m = 0; m < 3; ++m) { h1[m] += wx * fu[m]; h2[m] += wx * x * fu[m]; }
					if(split)
					{
						const double qxx = 2.0*uu;
						const double qxu[2] = {2.0*(u0*x + t0), 2.0*(u1*x + t1)};
						//  F_xu = k x^(k-1) phi' q_u + x^k (phi'' q_x q_u + phi' q_xu)
						for(int j = 0; j < 2; ++j)
						{
							const double inner = c[2]*qx*qu[j] + c[1]*qxu[j];
							y1[j] += w * e * (c[1]*qu[j] + x*inner);
							y2[j] += w * e * (2.0*x*c[1]*qu[j] + x*x*inner);
						}
						//  F_xx = k(k-1) x^(k-2) phi + 2k x^(k-1) phi' q_x + x^k (phi'' q_x^2 + phi' q_xx)
						const double inner = c[2]*qx*qx + c[1]*qxx;
						z1 += w * e * e * (2.0*c[1]*qx + x*inner);
						z2 += w * e * e * (2.0*f + 4.0*x*c[1]*qx + x*x*inner);
					}
				}
			}
			I[0] = I[0] + L * s1;
			I[1] = I[1] + L * s2;
			for(int j = 0; j < 2; ++j) { dI[0][j] += L * d1[j]; dI[1][j] += L * d2[j]; }
			if(Second) for(int m = 0; m < 3; ++m) { hI[0][m] += L * h1[m]; hI[1][m] += L * h2[m]; }
			if(split)
			{
				//  [0, x_s]: L = x_s; [x_s, 1]: L = 1 - x_s (sg the sign of dL/dx_s)
				const double sg = (pc == 0) ? 1.0 : -1.0;
				Qs[0] += sg * f1 + L * x1;
				Qs[1] += sg * f2 + L * x2;
				if(Second)
				{
					for(int j = 0; j < 2; ++j) { Qsu[0][j] += sg * d1[j] + L * y1[j]; Qsu[1][j] += sg * d2[j] + L * y2[j]; }
					Qss[0] += 2.0 * sg * x1 + L * z1;
					Qss[1] += 2.0 * sg * x2 + L * z2;
				}
			}
		}
		if(split)
		{
			//  dx_s/du_j = -(T_j + 2 x_s u_j)/U, d2x_s/du_i du_j = -2 (x_s,i u_j + x_s,j u_i + x_s delta_ij)/U
			const double uv[2] = {u0, u1}, Tv[2] = {T0, T1};
			double sj[2];
			for(int j = 0; j < 2; ++j) sj[j] = -(Tv[j] + 2.0*xs*uv[j]) / uu;
			for(int j = 0; j < 2; ++j) { dI[0][j] += Qs[0] * sj[j]; dI[1][j] += Qs[1] * sj[j]; }
			if(Second)
			{
				const double sh[3] = {-2.0*(2.0*sj[0]*uv[0] + xs)/uu, -2.0*(sj[0]*uv[1] + sj[1]*uv[0])/uu, -2.0*(2.0*sj[1]*uv[1] + xs)/uu};
				const int ii[3] = {0, 0, 1}, jj[3] = {0, 1, 1};
				for(int K = 0; K < 2; ++K)
					for(int m = 0; m < 3; ++m)
					{
						const int i = ii[m], j = jj[m];
						hI[K][m] += Qsu[K][i]*sj[j] + Qsu[K][j]*sj[i] + Qss[K]*sj[i]*sj[j] + Qs[K]*sh[m];
					}
			}
		}
		if(!two)
		{
			dI[0][1] = dI[1][1] = 0;
			if(Second) for(int k = 0; k < 2; ++k) hI[k][1] = hI[k][2] = 0;
		}
	}

	template<class S>
	void Piece(const S T[2], const S u[2], int dim, double mu0hat, const S &a, const S &b, bool towardB,
	           S &I1, S &I2) const
	{
		using namespace rheo;
		const rheo::GaussLegendre01<kNodes> &g = GL();
		const double *gp = towardB ? g.oz : g.z;
		const S L = b - a;
		S s1(0.0), s2(0.0);
		for(int i = 0; i < kNodes; ++i)
		{
			const S x = a + L * gp[i];
			const S t0 = T[0] + u[0] * x;
			S ss = t0 * t0;
			if(dim > 1) { const S t1 = T[1] + u[1] * x; ss = ss + t1 * t1; }
			const S f = FluidityQ(ss, mu0hat);
			s1 = s1 + (g.wz[i] * x) * f;
			s2 = s2 + (g.wz[i] * x) * (x * f);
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
	//  m(gd) and its logarithmic slope k = d ln m / d ln gd, with one pow
	void MK(double gd, double &m, double &k) const
	{
		const double w2 = (_Wi * gd) * (_Wi * gd);
		//  (1 + w^2)^((n-1)/2), 1 to the bit where 1 + w^2 is 1
		const double q = (1.0 + w2 == 1.0) ? 1.0 : std::pow(1.0 + w2, 0.5*(_n - 1.0));
		m = _beta + (1.0 - _beta) * q;
		k = (1.0 - _beta) * q * (_n - 1.0) * w2 / ((1.0 + w2) * m);
	}
	//  m and k as MK, and the slope of k, dk/d ln gd = k [2 (e z + 1)/(1 + z) - k],
	//  z = (Wi gd)^2, e = (n - 1)/2 (m k = (1 - beta)(1 + z)^e 2 e z/(1 + z))
	void MKK(double gd, double &m, double &k, double &kp) const
	{
		const double w2 = (_Wi * gd) * (_Wi * gd);
		const double e = 0.5*(_n - 1.0);
		MK(gd, m, k);
		kp = k * (2.0*(e*w2 + 1.0)/(1.0 + w2) - k);
	}
	//  phi(q) = g(sqrt(q)) and its first two derivatives by q at q (the
	//  derivatives 0 at q = 0, as Sqrt and Pow have them)
	void Coefs(double q, double mu0hat, double c[3]) const
	{
		c[1] = c[2] = 0;
		if(_kind == Ellis)
		{
			const double pe = std::pow(_E2 * q, _pE);
			c[0] = 1.0 + pe;
			if(q > 0)
			{
				const double iq = 1.0 / q;
				c[1] = _pE * pe * iq;
				c[2] = (_pE - 1.0) * c[1] * iq;
			}
			return;
		}
		if(_kind != Carreau) { c[0] = 1.0; return; }
		double cc[1][3];
		CarreauN(&q, 1, mu0hat, cc, 2);
		c[0] = cc[0][0]; c[1] = cc[0][1]; c[2] = cc[0][2];
	}
	//  Coefs for n nodes at once (ord: the order of the derivatives wanted),
	//  each node's arithmetic that of Coefs, so the values are the same to
	//  the bit; the Carreau inversions go stage by stage over the nodes, so
	//  that the independent ones overlap
	void CoefsN(const double *q, int n, double mu0hat, double (*c)[3], int ord) const
	{
		if(_kind == Carreau) { CarreauN(q, n, mu0hat, c, ord); return; }
		for(int i = 0; i < n; ++i) Coefs(q[i], mu0hat, c[i]);
	}
	//  The table of rho = W/Y^2 at the nodes of t, from the bracketed
	//  inversion (SolveFrom), with its slope d rho/dt = rho (1/(1 + k) - 1)
	//  d ln Y^2/dt, d ln Y^2/dt = 1/(1 + f) (from the left at the start of
	//  an octave, f = 1 there)
	void Tabulate()
	{
		_tabP.assign(kTab, 0.0); _tabSR.assign(kTab, 0.0); _tabSL.assign(kTab, 0.0);
		{
			const double e = 0.5*(_n - 1.0);
			_pc[0] = 1.0;
			for(int j = 1; j <= kPJ; ++j) _pc[j] = _pc[j - 1] * (e - (j - 1)) / j;
		}
		if(_Wi == 0 || _n == 1.0) return;
		for(int j = 0; j < kTab; ++j)
		{
			const int E = kE0 + j / kPer;
			const double f = (double)(j % kPer) / kPer;
			const double Y2 = std::ldexp(1.0 + f, E);
			const double gd = SolveFrom(std::sqrt(Y2) / _Wi);
			double m, k;
			MK(gd, m, k);
			const double W = (_Wi * gd) * (_Wi * gd);
			const double rho = W / Y2;
			const double d = rho * (1.0 / (1.0 + k) - 1.0);
			_tabP[j] = rho;
			_tabSR[j] = d / (1.0 + f);
			_tabSL[j] = (j % kPer == 0) ? d / 2.0 : d / (1.0 + f);
		}
	}
	//  The starting value of W for Y^2: within the table its cubic Hermite
	//  value in t (no log, exp or sqrt: t from the bits of Y^2), good to
	//  about 1e-8; below it (Y^2 < 2^kE0) Y^2 itself, good to about 1e-9.
	//  False above the table.
	bool GuessW(double Y2, double &W) const
	{
		if(Y2 < std::ldexp(1.0, kE0))
		{
			//  W = Y^2 (1 + O(Y^2)): one Newton step makes it exact
			W = Y2;
			return true;
		}
		int ex;
		const double mant = std::frexp(Y2, &ex);	// Y^2 = mant 2^ex, mant in [0.5, 1)
		const double u = ((double)(ex - 1 - kE0) + (2.0 * mant - 1.0)) * kPer;
		if(!(u < (double)(kTab - 1))) return false;
		const int j = (int)u;
		const double h = u - j, h2 = h*h, h3 = h2*h;
		const double dt = 1.0 / kPer;
		const double rho = (2.0*h3 - 3.0*h2 + 1.0) * _tabP[j] + (h3 - 2.0*h2 + h) * dt * _tabSR[j]
		                 + (-2.0*h3 + 3.0*h2) * _tabP[j + 1] + (h3 - h2) * dt * _tabSL[j + 1];
		W = Y2 * rho;
		return true;
	}
	//  Carreau's phi(q) = 1/m and (ord) its derivatives by q at n nodes. In
	//  squared variables, Y^2 = q (Wi/mu0hat)^2 and W = (Wi gdot)^2, the law
	//  reads m(W)^2 W = Y^2: from GuessW, Newton in W, each step one pow,
	//  F = 1 - Y^2/(m^2 W), d ln W = -F/(1 + k), until a step of at most
	//  2e-8 has been made (the error then about 1e-16; the power by its
	//  series on the plateau, PowW); m, k and k' = dk/d
	//  ln gd carried to its end (k by k' times the step, m by k, k' anew).
	//  Then, R = -ln m, X = ln Y: dR/dX = -k/(1 + k), d2R/dX2 = -k'/(1 + k)^3,
	//  dX/dq = 1/(2q), phi' = phi R'/(2q), phi'' = phi (R'^2 + R'' - 2R')/(4q^2). Above the table, and should Newton not settle, the
	//  bracketed inversion. The stages go over all nodes in turn; each
	//  node's arithmetic does not depend on the others, nor on n.
	void CarreauN(const double *q, int n, double mu0hat, double (*c)[3], int ord) const
	{
		enum { kMax = 32 };
		const double m0 = _beta + (1.0 - _beta);
		const double s = _Wi / mu0hat, e = 0.5*(_n - 1.0);
		double Y2[kMax], W[kMax] = {}, m[kMax] = {}, k[kMax] = {}, kp[kMax] = {};
		int st[kMax];	// 0 iterating, 1 settled, 2 the bracketed inversion, 3 at rest
		for(int i0 = 0; i0 < n; i0 += kMax)
		{
			const int nb = std::min((int)kMax, n - i0);
			const double *qb = q + i0;
			double (*cb)[3] = c + i0;
			for(int i = 0; i < nb; ++i)
			{
				if(!(qb[i] > 0) || _Wi == 0 || _n == 1.0) { st[i] = 3; continue; }
				Y2[i] = qb[i] * (s * s);
				st[i] = GuessW(Y2[i], W[i]) ? 0 : 2;
			}
			for(int it = 0; it < 8; ++it)
			{
				bool more = false;
				for(int i = 0; i < nb; ++i)
				{
					if(st[i] != 0) continue;
					const double w = W[i];
					const double p = PowW(w, e);
					const double mm = _beta + (1.0 - _beta) * p;
					const double inv = 1.0 / ((1.0 + w) * mm);
					const double kk = (1.0 - _beta) * p * (_n - 1.0) * w * inv;
					const double F = 1.0 - Y2[i] / (mm * mm * w);
					const double dl = -F / (1.0 + kk);
					W[i] = w * (1.0 + dl);
					if(std::fabs(dl) <= 2e-8)
					{
						//  carried to the end of the step, d ln gd = dl/2
						const double kq = kk * (2.0*(e*w + 1.0)*mm*inv - kk);
						k[i] = kk + kq * (0.5 * dl);
						m[i] = mm * (1.0 + kk * (0.5 * dl));
						st[i] = 1;
					}
					else more = true;
				}
				if(!more) break;
			}
			for(int i = 0; i < nb; ++i)
			{
				if(st[i] == 0 || st[i] == 2)
				{
					const double gd = SolveFrom(std::sqrt(qb[i]) / mu0hat);
					MKK(gd, m[i], k[i], kp[i]);
					W[i] = (_Wi * gd) * (_Wi * gd);
				}
				if(st[i] == 3)
				{
					cb[i][0] = 1.0 / m0;
					cb[i][1] = cb[i][2] = 0;
					continue;
				}
				const double phi = 1.0 / m[i];
				cb[i][0] = phi;
				cb[i][1] = cb[i][2] = 0;
				if(ord > 0)
				{
					const double i1k = 1.0 / (1.0 + k[i]), iq = 1.0 / qb[i];
					const double R1 = -k[i] * i1k;
					cb[i][1] = phi * R1 * (0.5 * iq);
					if(ord > 1)
					{
						//  R'^2 + R'' - 2R' with R'' - 2R' = k (5k + 2k^2 + 2(1 - e) W/(1 + W))/(1 + k)^3
						//  (k' = k (2(eW + 1)/(1 + W) - k)): free of the cancellation of
						//  the two terms of order 1/q on the plateau
						const double w = W[i], kk = k[i];
						const double D = kk * (5.0*kk + 2.0*kk*kk + 2.0*(1.0 - e)*w/(1.0 + w)) * (i1k * i1k * i1k);
						cb[i][2] = phi * 0.25 * (R1*R1 + D) * (iq * iq);
					}
				}
			}
		}
	}
public:
	//  m(gd) gd = y for gd, by CarreauN's inversion (gd = sqrt(W)/Wi).
	//  The result depends on y alone.
	double Solve(double y) const
	{
		if(!(y > 0)) return 0.0;
		if(_Wi == 0 || _n == 1.0) return y / (_beta + (1.0 - _beta));
		const double Y2 = (_Wi * y) * (_Wi * y);
		double W;
		if(!GuessW(Y2, W)) return SolveFrom(y);
		const double e = 0.5*(_n - 1.0);
		for(int it = 0; it < 8; ++it)
		{
			const double p = PowW(W, e);
			const double mm = _beta + (1.0 - _beta) * p;
			const double kk = (1.0 - _beta) * p * (_n - 1.0) * W / ((1.0 + W) * mm);
			const double F = 1.0 - Y2 / (mm * mm * W);
			const double dl = -F / (1.0 + kk);
			W = W * (1.0 + dl);
			if(std::fabs(dl) <= 2e-8) return std::sqrt(W) / _Wi;
		}
		return SolveFrom(y);
	}
	//  The bracketed inversion: a prediction, then Newton in t = ln gd.
	//
	//  The prediction inverts the Carreau law without mu_inf exactly in its
	//  two limits, gd = y below the knee and (Wi^(1-n) y)^(1/n) far above
	//  it, Wi y (1 + (Wi y)^2)^((1/n - 1)/2) in between; with mu_inf the
	//  law turns back to gd = y / beta at the highest rates, and the
	//  prediction is the smaller of the two. In t the function
	//  F(t) = ln(m gd) - ln y rises with slope 1 + k, between n and 1
	//  (between min(n, ...) and 1 with mu_inf), so Newton from a prediction
	//  within a factor of two converges in a few steps; each takes one
	//  pow. The steps are kept inside the bracket the signs of F give.
	//  The source of the table, and the fallback outside it.
	double SolveFrom(double y) const
	{
		if(!(y > 0)) return 0.0;
		if(_Wi == 0 || _n == 1.0) return y / (_beta + (1.0 - _beta));
		const double Y = _Wi * y;
		double gd = y * std::pow(1.0 + Y*Y, 0.5*(1.0/_n - 1.0));
		if(_beta > 0) gd = std::min(gd, y / _beta);
		const double ly = std::log(y);
		double t = std::log(gd), lo = -HUGE_VAL, hi = HUGE_VAL;
		//  Until a step is below 1e-8 (the error then about 1e-16, Newton
		//  being quadratic), and one step more: a fixed end, never a test
		//  at the level of rounding
		bool last = false;
		for(int it = 0; it < 100; ++it)
		{
			double m, k;
			MK(gd, m, k);
			const double F = std::log(m) + t - ly;
			if(F == 0) break;
			if(F > 0) hi = std::min(hi, t); else lo = std::max(lo, t);
			if(last)
			{
				//  the last step in gd itself, not in t: exp(t) would cost
				//  |t| ulps of gd
				const double r = (m * gd - y) / (m * gd);
				gd = gd * (1.0 - r / (1.0 + k));
				break;
			}
			double tn = t - F / (1.0 + k);
			if(!(tn >= lo && tn <= hi))		// outside the bracket: halve it
				tn = (std::isfinite(lo) && std::isfinite(hi)) ? 0.5*(lo + hi) : (F > 0 ? t - 1.0 : t + 1.0);
			const bool small = std::fabs(tn - t) <= 1e-8;
			t = tn;
			gd = std::exp(t);
			if(small) last = true;
		}
		return gd;
	}
private:
	//  The shear rate as a function of the number type: the converged value,
	//  then as many Newton steps in S as S has orders of derivatives (one
	//  step from the converged value gives the first derivatives exactly by
	//  the implicit function, a second the second derivatives); none for a
	//  plain double.
	template<class S> struct Order { enum { value = 0 }; };
	template<class V, int N> struct Order<Dual<V, N> > { enum { value = 1 + Order<V>::value }; };
	//  Carreau: the fluidity 1/m at the shear rate of the Newtonian rate y.
	//  With first derivatives (Dual<double, N>) they come from the implicit
	//  function: dgd/dy = 1/(m (1 + k)), d(1/m)/dgd = -k/(m gd), k the
	//  logarithmic slope of m, at the converged gd (one pow); otherwise
	//  through ShearRate.
	template<class S>
	S CarreauG(const S &y) const
	{
		const S gd = ShearRate(y);
		return 1.0 / M(gd);
	}
	double CarreauG(double y) const
	{
		const double q = y * y;
		double c[1][3];
		CarreauN(&q, 1, 1.0, c, 0);
		return c[0][0];
	}
	template<int N>
	Dual<double, N> CarreauG(const Dual<double, N> &y) const
	{
		const double gd = Solve(y.v);
		Dual<double, N> g;
		if(!(gd > 0)) { g.v = 1.0 / (_beta + (1.0 - _beta)); return g; }	// at rest: m(0), derivative 0
		double m, k;
		MK(gd, m, k);
		g.v = 1.0 / m;
		const double c = (-k / (m * gd)) / (m * (1.0 + k));		// d(1/m)/dy
		for(int i = 0; i < N; ++i) g.d[i] = c * y.d[i];
		return g;
	}
	template<class S>
	S ShearRate(const S &y) const
	{
		using namespace rheo;
		S gd(Solve(Val(y)));
		for(int k = 0; k < (int)Order<S>::value; ++k)
			gd = gd - (M(gd) * gd - y) / (M(gd) + dM(gd) * gd);
		return gd;
	}
};

}	// namespace yuzen

#endif // YUZEN_RHEOLOGY_H
