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
*  kink of the Ellis fluidity). The derivatives the Jacobian needs are
*  those of the same quadrature, the split point moving with u: written
*  out to first and second order (Integrals1, Integrals2), or through the
*  dual numbers below (Integrals is a template on the number type). At each
*  node the law is evaluated once, with its derivatives in q = |tau|^2
*  (Coefs): Ellis by one pow; Carreau by inverting s = mu0hat m(gd) gd from
*  a tabulated starting value with Newton in gd (Solve), one pow a step,
*  the derivatives from the implicit function.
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
		if(_kind == Carreau) return CarreauPhi(q, mu0hat, nullptr);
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
		if(split)
		{
			Piece(T, u, dim, mu0hat, S(0.0), xs, I1, I2);
			Piece(T, u, dim, mu0hat, xs, S(1.0), I1, I2);
		}
		else Piece(T, u, dim, mu0hat, S(0.0), S(1.0), I1, I2);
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
	{ IntegralsU<false>(T, u, dim, mu0hat, I, dI, nullptr); }
	/**
	 * @brief Integrals1 (the same values to the bit) and the second
	 *        derivatives, hI[k] = (d2/du0^2, d2/du0du1, d2/du1^2) of I_k.
	 */
	void Integrals2(const double T[2], const double u[2], int dim, double mu0hat,
	                double I[2], double dI[2][2], double hI[2][3]) const
	{ IntegralsU<true>(T, u, dim, mu0hat, I, dI, hI); }

private:
	Kind _kind = Newtonian;
	double _E = 0, _alpha = 2, _E2 = 0, _pE = 0.5;
	double _Wi = 0, _n = 1, _beta = 0;
	//  Carreau: R = ln(Z/Y) = -ln m and its first two derivatives by X at
	//  X = ln Y = kX0 + i kDX, Y = Wi y, Z = Wi gdot (Tabulate)
	enum { kTab = 2001 };
	static constexpr double kX0 = -10.0, kDX = 0.025;
	static constexpr double kY0 = 4.5399929762484854e-05;	// e^kX0
	std::vector<double> _tabR, _tabS, _tabC;

	static const rheo::GaussLegendre01<kNodes> &GL() { static const rheo::GaussLegendre01<kNodes> g; return g; }

	//  Integrals1 (Second false) and Integrals2. Per node: the fluidity and
	//  its derivatives in q = |T + u x|^2 from one evaluation of the law
	//  (Coefs); F = x^k phi, and its derivatives by x and u through q. The
	//  pieces are [0, x_s] and [x_s, 1] with the split, [0, 1] without; the
	//  derivatives with the ends fixed, then those by the moving end x_s =
	//  -T.u/u.u by the chain rule: dQ/du = Q_u + Q_s s_j, d2Q/du_i du_j =
	//  Q_uiuj + Q_sui s_j + Q_suj s_i + Q_ss s_i s_j + Q_s s_ij. The values
	//  are formed as Piece<double> forms them, operation for operation.
	template<bool Second>
	void IntegralsU(const double T[2], const double u[2], int dim, double mu0hat,
	                double I[2], double dI[2][2], double hI[2][3]) const
	{
		I[0] = I[1] = 0; dI[0][0] = dI[0][1] = dI[1][0] = dI[1][1] = 0;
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
			double s1 = 0, s2 = 0;				// sum w F (as Piece<double>)
			double d1[2] = {0, 0}, d2[2] = {0, 0};		// sum w F_u
			double x1 = 0, x2 = 0;				// sum w e F_x
			double f1 = 0, f2 = 0;				// sum w F
			double h1[3] = {0, 0, 0}, h2[3] = {0, 0, 0};	// sum w F_uu
			double y1[2] = {0, 0}, y2[2] = {0, 0};		// sum w e F_xu
			double z1 = 0, z2 = 0;				// sum w e^2 F_xx
			for(int i = 0; i < kNodes; ++i)
			{
				const double w = g.w[i];
				const double x = a + L * g.x[i];
				const double t0 = T0 + u0 * x;
				double ss = t0 * t0;
				double t1 = 0;
				if(two) { t1 = T1 + u1 * x; ss = ss + t1 * t1; }
				double c[3];
				Coefs(ss, mu0hat, c);
				const double f = c[0];
				const double wx = w * x;
				s1 = s1 + wx * f;
				s2 = s2 + wx * (x * f);
				//  dq/du_j = 2 t_j x: w F_u = w x^k phi' 2 t_j x
				const double p1 = wx * c[1] * 2.0 * x;
				d1[0] += p1 * t0; d1[1] += p1 * t1;
				d2[0] += p1 * x * t0; d2[1] += p1 * x * t1;
				//  the moving end's share of a node, dx/dx_s: xi on [0, x_s],
				//  1 - xi on [x_s, 1]
				const double e = (pc == 0) ? g.x[i] : 1.0 - g.x[i];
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
			const S f = FluidityQ(ss, mu0hat);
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
		CarreauPhi(q, mu0hat, c);
	}
	//  m(gd) gd = y for gd: a prediction, then Newton in t = ln gd.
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
	//  The result does not depend on anything but y: the same y gives the
	//  same gd, whatever came before.
	//  The table of R(X) = ln(Z/Y) = -ln m, R' = -k/(1 + k) and R'' =
	//  -k'/(1 + k)^3 (k' = dk/d ln gd) from the bracketed inversion
	//  (SolveFrom) at each node
	void Tabulate()
	{
		_tabR.assign(kTab, 0.0); _tabS.assign(kTab, 0.0); _tabC.assign(kTab, 0.0);
		if(_Wi == 0 || _n == 1.0) return;
		for(int i = 0; i < kTab; ++i)
		{
			const double Y = std::exp(kX0 + i*kDX);
			const double gd = SolveFrom(Y / _Wi);
			double m, k, kp;
			MKK(gd, m, k, kp);
			_tabR[i] = -std::log(m);
			_tabS[i] = -k / (1.0 + k);
			_tabC[i] = -kp / ((1.0 + k)*(1.0 + k)*(1.0 + k));
		}
	}
	//  R and (dR1, dR2 given) its derivatives by X from the quintic Hermite
	//  interpolant of the table (u = (X - kX0)/kDX within it): the starting
	//  value of SolveM
	double TableR(double u, double *dR1, double *dR2) const
	{
		const int i = std::min((int)u, (int)kTab - 2);
		const double s = u - i, s2 = s*s, s3 = s2*s, s4 = s3*s, s5 = s4*s;
		const double h = kDX;
		const double f0 = _tabR[i], f1 = _tabR[i + 1];
		const double d0 = h*_tabS[i], d1 = h*_tabS[i + 1];
		const double c0 = h*h*_tabC[i], c1 = h*h*_tabC[i + 1];
		const double R = f0*(1.0 - 10.0*s3 + 15.0*s4 - 6.0*s5) + d0*(s - 6.0*s3 + 8.0*s4 - 3.0*s5)
		               + c0*(0.5*s2 - 1.5*s3 + 1.5*s4 - 0.5*s5) + c1*(0.5*s3 - s4 + 0.5*s5)
		               + d1*(-4.0*s3 + 7.0*s4 - 3.0*s5) + f1*(10.0*s3 - 15.0*s4 + 6.0*s5);
		if(dR1)
		{
			const double g = f0*(-30.0*s2 + 60.0*s3 - 30.0*s4) + d0*(1.0 - 18.0*s2 + 32.0*s3 - 15.0*s4)
			               + c0*(s - 4.5*s2 + 6.0*s3 - 2.5*s4) + c1*(1.5*s2 - 4.0*s3 + 2.5*s4)
			               + d1*(-12.0*s2 + 28.0*s3 - 15.0*s4) + f1*(30.0*s2 - 60.0*s3 + 30.0*s4);
			const double gg = f0*(-60.0*s + 180.0*s2 - 120.0*s3) + d0*(-36.0*s + 96.0*s2 - 60.0*s3)
			                + c0*(1.0 - 9.0*s + 18.0*s2 - 10.0*s3) + c1*(3.0*s - 12.0*s2 + 10.0*s3)
			                + d1*(-24.0*s + 84.0*s2 - 60.0*s3) + f1*(60.0*s - 180.0*s2 + 120.0*s3);
			*dR1 = g / h;
			*dR2 = gg / (h*h);
		}
		return R;
	}
	//  Carreau's phi(q) = 1/m at y = sqrt(q)/mu0hat and (c given) its first
	//  two derivatives by q, from the inversion (SolveM) and the implicit
	//  function
	double CarreauPhi(double q, double mu0hat, double *c) const
	{
		const double y = std::sqrt(q) / mu0hat;
		double gd, m, k, kp;
		SolveM(y, gd, m, k, kp);
		if(!(gd > 0))
		{
			const double g0 = 1.0 / (_beta + (1.0 - _beta));
			if(c) { c[0] = g0; c[1] = c[2] = 0; }
			return g0;
		}
		const double phi = 1.0 / m;
		if(c)
		{
			c[0] = phi;
			//  G(y) = 1/m: G' = -R/y, R = k/(m (1 + k)) (m gd = y), dln gd/dy =
			//  1/(y (1 + k)), dR/dln gd = (k' - k^2 (1 + k))/(m (1 + k)^2)
			const double iy = 1.0 / y, i1k = 1.0 / (1.0 + k), iq = 1.0 / q;
			const double Rr = k * phi * i1k;
			const double g1 = -Rr * iy;
			const double dR = (kp - k*k*(1.0 + k)) * phi * i1k * i1k;
			const double g2 = (Rr - dR * i1k) * iy * iy;
			//  y = sqrt(q)/mu0hat: dy/dq = y/(2q), d2y/dq2 = -y/(4q^2)
			const double yq = 0.5 * y * iq;
			c[1] = g1 * yq;
			c[2] = g2 * yq * yq - 0.25 * g1 * y * iq * iq;
		}
		return phi;
	}
	//  m(gd) gd = y for gd. A starting value (within the table its
	//  interpolated ln(Z/Y), good to about 1e-14; below it, Wi y <
	//  e^-10, the predictor of SolveFrom, good there to rounding), then
	//  Newton in gd, each step one pow, until a step below 1e-8 (relative)
	//  is made, the error then about 1e-16; above the table (Wi y > e^40),
	//  and should Newton not settle, SolveFrom. The result depends on y
	//  alone.
	double Solve(double y) const
	{
		double gd, m, k, kp;
		SolveM(y, gd, m, k, kp);
		return gd;
	}
	//  Solve with m, k and k' = dk/d ln gd at the result: k that of the last
	//  Newton step's start carried to its end by k' times the step, m = y/gd
	//  (the residual then gone), k' (MKK) of those, good to the square of
	//  the step
	void SolveM(double y, double &gd, double &m, double &k, double &kp) const
	{
		k = kp = 0;
		m = _beta + (1.0 - _beta);
		if(!(y > 0)) { gd = 0.0; return; }
		if(_Wi == 0 || _n == 1.0) { gd = y / (_beta + (1.0 - _beta)); return; }
		const double Y = _Wi * y;
		const double u = (Y < kY0) ? -1.0 : (std::log(Y) - kX0) / kDX;
		if(u < 0.0)
		{
			gd = (1.0 + Y*Y == 1.0) ? y : y * std::pow(1.0 + Y*Y, 0.5*(1.0/_n - 1.0));
			if(_beta > 0) gd = std::min(gd, y / _beta);
		}
		else if(u < (double)(kTab - 1)) gd = y * std::exp(TableR(u, nullptr, nullptr));
		else { gd = SolveFrom(y); MKK(gd, m, k, kp); return; }
		const double e = 0.5*(_n - 1.0);
		for(int it = 0; it < 8; ++it)
		{
			//  MK, with 1/((1 + w^2) m) kept for k'
			const double w2 = (_Wi * gd) * (_Wi * gd);
			const double q = (1.0 + w2 == 1.0) ? 1.0 : std::pow(1.0 + w2, e);
			m = _beta + (1.0 - _beta) * q;
			const double inv = 1.0 / ((1.0 + w2) * m);
			k = (1.0 - _beta) * q * (_n - 1.0) * w2 * inv;
			const double r = (m * gd - y) / (m * gd);
			const double dl = -r / (1.0 + k);
			gd = gd * (1.0 + dl);
			if(std::fabs(r) <= 1e-8)
			{
				kp = k * (2.0*(e*w2 + 1.0)*m*inv - k);
				k = k + kp * dl;
				m = y / gd;
				const double w2f = (_Wi * gd) * (_Wi * gd);
				kp = k * (2.0*(e*w2f + 1.0)/(1.0 + w2f) - k);
				return;
			}
		}
		gd = SolveFrom(y);
		MKK(gd, m, k, kp);
	}
	//  The bracketed inversion, from the predictor below (the table's
	//  source, and the fallback outside it)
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
		double gd, m, k, kp;
		SolveM(y, gd, m, k, kp);
		return 1.0 / m;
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
