/**************************************************************************
*  Yuzen - thin liquid film flow solver (lubrication approximation)
*
*  Curvature.h : the full curvature of the free surface at a cell
*                (Physics.LaplacePressure.Curvature = "full")
*
*  The capillary pressure is sigma times the curvature of the free surface
*  f = h + s. The lubrication approximation takes lap f for it; the full
*  curvature is, dimensionless (x by L0, f by h0, eps = h0/L0),
*
*      K = div( grad f / sqrt(1 + eps^2 |grad f|^2) ),
*
*  the variation of the surface energy int sigma sqrt(1 + eps^2 |grad f|^2)
*  / eps^2 dA (with eps -> 0 it is lap f again). At a cell it is formed from
*  the fluxes w g_n of its faces,
*
*      K = (F_xp - F_xm)/dx + (F_yp - F_ym)/dy,   F = w g_n,
*      w = 1 / sqrt(1 + eps^2 (g_n^2 + g_t^2)),
*
*  g_n the difference across the face over its spacing and g_t the
*  derivative along it, the mean of the central differences of the two
*  cells: K at a cell is then a function of its 3 x 3 block alone, the same
*  function whichever cell asks for it, and with eps = 0 it is the
*  five-point Laplacian. In 1-D g_t = 0, and K is the exact variation of
*  the discrete energy sum_faces [sqrt(1 + eps^2 g_n^2) - 1]/eps^2 dx.
*
*  Copyright 2017-2026 Suguru Shiratori, Tokyo City University
*  SPDX-License-Identifier: Apache-2.0
**************************************************************************/

#ifndef YUZEN_CURVATURE_H
#define YUZEN_CURVATURE_H

#include <cmath>

namespace yuzen {
namespace curvature {

/**
 * @brief The flux w g_n of one face and, if dgn is given, its derivatives
 *        by g_n and g_t.
 */
inline double FaceFlux(double gn, double gt, double e2, double *dgn, double *dgt)
{
	const double w = 1.0 / std::sqrt(1.0 + e2 * (gn*gn + gt*gt));
	if(dgn)
	{
		const double w3 = w*w*w;
		*dgn = w - e2 * w3 * gn * gn;
		*dgt = -e2 * w3 * gn * gt;
	}
	return w * gn;
}

/**
 * @brief The full curvature at the centre of the 3 x 3 block v[ox+1][oy+1]
 *        and, if dK is given, its derivatives by each value of the block
 *        (written over, not added to); if Kw is given, the five-point
 *        weights w_f/dn^2 of the faces as they stand, sum Kw v = K.
 * @param v      the values of f = h + s on the 3 x 3 block about the cell
 * @param dx     cell width in x
 * @param dy     cell width in y (not read when nAxis is 1)
 * @param nAxis  1: only the middle row v[.][1] is used, with no
 *               tangential derivative; 2: the whole block
 * @param e2     eps^2 = 1/As, the square of the slope scale
 * @param dK     if not null, receives dK/dv for each value of the block
 * @param Kw     if not null, receives the five-point weights w_f/dn^2
 */
inline double At(const double v[3][3], double dx, double dy, int nAxis, double e2, double dK[3][3],
                 double Kw[3][3] = nullptr)
{
	if(dK) for(int i = 0; i < 3; ++i) for(int j = 0; j < 3; ++j) dK[i][j] = 0;
	if(Kw) for(int i = 0; i < 3; ++i) for(int j = 0; j < 3; ++j) Kw[i][j] = 0;
	//  (Kw: the five-point weights w_f/dn^2 with the face weights held, so
	//  that sum Kw v = K: K as a product of a matrix of the film with it)
	auto wOf = [e2](double gn, double gt) { return 1.0 / std::sqrt(1.0 + e2 * (gn*gn + gt*gt)); };
	const double rx = 1.0 / dx;
	double gn, gt, an, at;
	const bool d = (dK != nullptr);
	//  x faces
	const double ty = (nAxis > 1) ? 1.0 / (4.0 * dy) : 0.0;
	gn = (v[2][1] - v[1][1]) * rx;
	gt = (nAxis > 1) ? ((v[1][2] - v[1][0]) + (v[2][2] - v[2][0])) * ty : 0.0;
	const double Fxp = FaceFlux(gn, gt, e2, d ? &an : nullptr, d ? &at : nullptr);
	if(Kw) { const double w = wOf(gn, gt) * rx * rx; Kw[2][1] += w; Kw[1][1] -= w; }
	if(d)
	{
		dK[2][1] += an * rx * rx;  dK[1][1] -= an * rx * rx;
		if(nAxis > 1)
		{
			const double c = at * ty * rx;
			dK[1][2] += c; dK[1][0] -= c; dK[2][2] += c; dK[2][0] -= c;
		}
	}
	gn = (v[1][1] - v[0][1]) * rx;
	gt = (nAxis > 1) ? ((v[0][2] - v[0][0]) + (v[1][2] - v[1][0])) * ty : 0.0;
	const double Fxm = FaceFlux(gn, gt, e2, d ? &an : nullptr, d ? &at : nullptr);
	if(Kw) { const double w = wOf(gn, gt) * rx * rx; Kw[0][1] += w; Kw[1][1] -= w; }
	if(d)
	{
		dK[1][1] -= an * rx * rx;  dK[0][1] += an * rx * rx;
		if(nAxis > 1)
		{
			const double c = at * ty * rx;
			dK[0][2] -= c; dK[0][0] += c; dK[1][2] -= c; dK[1][0] += c;
		}
	}
	double K = (Fxp - Fxm) * rx;
	if(nAxis < 2) return K;
	//  y faces
	const double ry = 1.0 / dy, tx = 1.0 / (4.0 * dx);
	gn = (v[1][2] - v[1][1]) * ry;
	gt = ((v[2][1] - v[0][1]) + (v[2][2] - v[0][2])) * tx;
	const double Fyp = FaceFlux(gn, gt, e2, d ? &an : nullptr, d ? &at : nullptr);
	if(Kw) { const double w = wOf(gn, gt) * ry * ry; Kw[1][2] += w; Kw[1][1] -= w; }
	if(d)
	{
		dK[1][2] += an * ry * ry;  dK[1][1] -= an * ry * ry;
		const double c = at * tx * ry;
		dK[2][1] += c; dK[0][1] -= c; dK[2][2] += c; dK[0][2] -= c;
	}
	gn = (v[1][1] - v[1][0]) * ry;
	gt = ((v[2][0] - v[0][0]) + (v[2][1] - v[0][1])) * tx;
	const double Fym = FaceFlux(gn, gt, e2, d ? &an : nullptr, d ? &at : nullptr);
	if(Kw) { const double w = wOf(gn, gt) * ry * ry; Kw[1][0] += w; Kw[1][1] -= w; }
	if(d)
	{
		dK[1][1] -= an * ry * ry;  dK[1][0] += an * ry * ry;
		const double c = at * tx * ry;
		dK[2][0] -= c; dK[0][0] += c; dK[2][1] -= c; dK[0][1] += c;
	}
	K += (Fyp - Fym) * ry;
	return K;
}

/**
 * @brief The surface energy of a face per unit area, over sigma:
 *        g_n^2 / (1 + sqrt(1 + eps^2 (g_n^2 + g_t^2))), which sums over the
 *        x and the y faces to [sqrt(1 + eps^2 |grad f|^2) - 1]/eps^2 and is
 *        g_n^2/2 with eps = 0 (EnergyBudget.h).
 */
inline double FaceEnergy(double gn, double gt, double e2)
{
	return gn * gn / (1.0 + std::sqrt(1.0 + e2 * (gn*gn + gt*gt)));
}

/**
 * @brief The 3 x 3 block of the values get(s) about the site k, by the
 *        shifts sh(s, axis, +-1); in 1-D the middle row only, the others
 *        copies of it.
 */
template<class Site, class Shift, class Get>
inline void Gather(Site k, int nAxis, const Shift &sh, const Get &get, double v[3][3])
{
	Site row[3] = {sh(k, 0, -1), k, sh(k, 0, +1)};
	for(int i = 0; i < 3; ++i)
	{
		if(nAxis > 1)
		{
			Site m = sh(row[i], 1, -1), p = sh(row[i], 1, +1);
			v[i][0] = get(m); v[i][1] = get(row[i]); v[i][2] = get(p);
		}
		else v[i][0] = v[i][1] = v[i][2] = get(row[i]);
	}
}

}	// namespace curvature
}	// namespace yuzen

#endif // YUZEN_CURVATURE_H
