/**************************************************************************
*  Yuzen - thin liquid film flow solver (lubrication approximation)
*
*  CoriolisProfile.h : the factors the Coriolis force of the rotating frame
*                      puts on the mobilities of the film
*
*  In the frame of a substrate turning at w, with the Coriolis force kept
*  and the convective inertia dropped, the velocity of the film U = u + i v
*  (u along the in-plane forcing G per unit mass, v along e_z x G) obeys
*
*      nu U_zz - 2 i w U = -G,   U(0) = 0,   U_z(h) = tau/mu,
*
*  an Ekman layer of depth delta = sqrt(nu/|w|). With k = (1+i)/delta and
*  kappa = k h = (1+i) x, x = h/delta, the flux of a forcing G and of a
*  surface stress tau are
*
*      Q_G   = G h^3/(3 nu) phi(kappa),    phi(z) = 3 (z - tanh z) / z^3,
*      Q_tau = tau h^2/(2 mu) psi(kappa),  psi(z) = 2 (1 - sech z) / z^2,
*
*  both 1 at kappa = 0 (the lubrication flux). The real parts multiply the
*  mobilities along the forcing; the imaginary parts, times the sign of w,
*  give the flux along e_z x G (negative for w > 0: the flow is deflected
*  against the rotation). For small x
*
*      Re phi = 1 - (68/105) x^4 + ...,   Im phi = -(4/5) x^2 + ...,
*
*  so the correction to the radial flux is of order (h/delta)^4 = Ro^2,
*  Ro = w h^2/nu, and the deflection of order Ro. For h >> delta, Re phi
*  falls as 3/(2 x^3): the radial mobility h^3 Re phi tends to a constant
*  of order delta^3 (the Ekman transport), and goes through a maximum of
*  1.09 times that at x = 1.57.
*
*  phi and psi and their derivatives are summed from their Taylor series
*  for |x| < 0.5 (they converge for |kappa| < pi/2, x < 1.11), where the
*  closed forms lose digits to cancellation, and taken from the closed
*  forms (std::complex) above.
*
*  Copyright 2017-2026 Suguru Shiratori, Tokyo City University
*  SPDX-License-Identifier: Apache-2.0
**************************************************************************/
#ifndef YUZEN_CORIOLIS_PROFILE_H
#define YUZEN_CORIOLIS_PROFILE_H

#include <cmath>
#include <complex>

namespace yuzen {

namespace coriolis {

typedef std::complex<double> cplx;

//  Coefficients of phi(z) = sum_n a_n z^(2n) and psi(z) = sum_n b_n z^(2n),
//  from tanh z = sum 2^(2n)(2^(2n)-1) B_2n z^(2n-1)/(2n)! and
//  sech z = sum E_2n z^(2n)/(2n)! (Bernoulli and Euler numbers): a_n = -3 t_(n+2),
//  t_m the coefficient of z^(2m-1) in tanh; b_n = -2 s_(n+1), s_m that of
//  z^(2m) in sech.
struct Series
{
	static const int N = 32;
	double a[N], b[N];
	Series()
	{
		//  Bernoulli numbers B_2m and Euler numbers E_2m (as doubles, by the
		//  recurrences), then the series coefficients
		double B[N + 4], E[N + 4];
		//  B_2m by the Akiyama-Tanigawa algorithm would lose digits; use the
		//  recurrence of the tangent numbers instead: tanh's coefficients
		//  T_m follow from tan via T_m = (-1)^(m-1) tan_m, and tan_m from
		//  the derivative recurrence of tan (zigzag numbers).
		(void)B; (void)E;
		const int M = N + 3;
		//  Zigzag numbers A_n (Seidel / boustrophedon), exact in double up
		//  to the size needed here only through n ~ 25; beyond, relative
		//  rounding of 1e-16 is still what the coefficients need.
		double Z[2 * (N + 4) + 2];
		{
			const int K = 2 * M + 1;
			double row[2 * (N + 4) + 2], nxt[2 * (N + 4) + 2];
			row[0] = 1.0; Z[0] = 1.0;
			for(int n = 1; n <= K; ++n)
			{
				nxt[0] = 0.0;
				for(int k = 1; k <= n; ++k) nxt[k] = nxt[k-1] + row[n-k];
				for(int k = 0; k <= n; ++k) row[k] = nxt[k];
				Z[n] = row[n];
			}
		}
		//  tan z = sum_{m>=1} Z_(2m-1) z^(2m-1)/(2m-1)!; tanh: alternate signs.
		//  sec z = sum_{m>=0} Z_(2m) z^(2m)/(2m)!; sech: alternate signs.
		double t[N + 4], s[N + 4];
		double fact = 1.0;			// (2m-1)! and (2m)! built along
		for(int m = 0; m <= M; ++m)
		{
			const double f2m = (m == 0) ? 1.0 : fact * (2.0*m - 1.0) * (2.0*m);
			if(m > 0)
			{
				const double f2m1 = fact * (2.0*m - 1.0);		// (2m-1)!
				t[m] = ((m % 2 == 1) ? 1.0 : -1.0) * Z[2*m - 1] / f2m1;
			}
			else t[0] = 0.0;
			s[m] = ((m % 2 == 0) ? 1.0 : -1.0) * Z[2*m] / f2m;
			fact = f2m;
		}
		for(int n = 0; n < N; ++n)
		{
			a[n] = (n + 2 <= M) ? -3.0 * t[n + 2] : 0.0;
			b[n] = (n + 1 <= M) ? -2.0 * s[n + 1] : 0.0;
		}
	}
};

inline const Series& Coef() { static const Series s; return s; }

//  The threshold in x = h/delta below which the series are summed
static const double kSeriesX = 0.5;

/**
 * @brief phi((1+i)x) and d phi/dx (by x, the chain factor (1+i) included).
 */
inline void Phi(double x, cplx &f, cplx &df)
{
	const double ax = std::fabs(x);
	if(ax < kSeriesX)
	{
		const Series &c = Coef();
		const cplx z2(0.0, 2.0*x*x);		// kappa^2 = 2 i x^2
		cplx p(c.a[Series::N - 1]), dp(0.0);
		for(int n = Series::N - 2; n >= 0; --n) { dp = dp * z2 + p; p = p * z2 + c.a[n]; }
		f = p;
		df = dp * cplx(0.0, 4.0*x);			// d(kappa^2)/dx = 4 i x
		return;
	}
	const cplx k(1.0, 1.0), z = k * x;
	const cplx th = std::tanh(z), z2 = z*z, z3 = z2*z;
	f = 3.0 * (z - th) / z3;
	//  d/dz [3 (z - tanh z) / z^3] = 3 tanh^2 z / z^3 - 3 f / z (f as above, times 1/3 each: 9 (z - tanh z)/z^4)
	const cplx dfz = 3.0 * th * th / z3 - 3.0 * f / z;
	df = dfz * k;
}

/**
 * @brief psi((1+i)x) and d psi/dx.
 */
inline void Psi(double x, cplx &f, cplx &df)
{
	const double ax = std::fabs(x);
	if(ax < kSeriesX)
	{
		const Series &c = Coef();
		const cplx z2(0.0, 2.0*x*x);
		cplx p(c.b[Series::N - 1]), dp(0.0);
		for(int n = Series::N - 2; n >= 0; --n) { dp = dp * z2 + p; p = p * z2 + c.b[n]; }
		f = p;
		df = dp * cplx(0.0, 4.0*x);
		return;
	}
	const cplx k(1.0, 1.0), z = k * x;
	const cplx sech = 1.0 / std::cosh(z), z2 = z*z;
	f = 2.0 * (1.0 - sech) / z2;
	//  d/dz: 2 sech tanh / z^2 - 2 f / z
	const cplx dfz = 2.0 * sech * std::tanh(z) / z2 - 2.0 * f / z;
	df = dfz * k;
}

}	// namespace coriolis
}	// namespace yuzen

#endif // YUZEN_CORIOLIS_PROFILE_H
