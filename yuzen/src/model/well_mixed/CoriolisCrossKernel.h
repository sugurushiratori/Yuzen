/**************************************************************************
*  Yuzen - thin liquid film flow solver (lubrication approximation)
*
*  CoriolisCrossKernel.h : the flux across the gradient that the Coriolis
*                          force turns out of the potential terms and the
*                          Marangoni flux (2-D)
*
*  With the Coriolis factors (Physics.Centrifugal.Coriolis; Mobility.h,
*  CoriolisProfile.h) a forcing G = -grad Phi uniform across the film moves
*  the liquid by h^3/(3 mu) [Re phi G + sign(w) Im phi e_z x G], and a
*  surface tension gradient by h^2/(2 mu) [Re psi + sign(w) Im psi e_z x]
*  grad sigma. The kernels of the terms carry the parts along the gradient
*  (their mobilities take the real parts); this one carries the parts across
*  it, for the capillary pressure, the vertical gravity and the disjoining
*  pressure together, whose potential is (dimensionless; theory.md)
*
*      Phi = -sigma_f lap(H + S) + Bo (H + S) - Dp Pi(H),
*
*  sigma_f that of the face, as the capillary term has it, and for the
*  Marangoni flux. In dimensionless form, along +x and +y,
*
*      Qx =  (1/3) Dperp_f/mu_f dPhi/dy - (As Ma/2) h_f Sperp(h_f)/mu_f dc/dy,
*      Qy = -(1/3) Dperp_f/mu_f dPhi/dx + (As Ma/2) h_f Sperp(h_f)/mu_f dc/dx,
*
*  Dperp_f = Mobility::FacePerp (zero where either side is dry), Sperp =
*  Mobility::ShearPerp, h_f the mean of the two cells. The derivative along
*  the face is the mean of the central differences of the two cells,
*  (v(lo,+t) + v(hi,+t) - v(lo,-t) - v(hi,-t)) / (4 dt), with Phi formed at
*  each of those cells from its five-point Laplacian: the row of a cell then
*  reaches 21 points, the 5 x 5 block without its corners. With the full
*  curvature (Physics.LaplacePressure.Curvature = "full"; Curvature.h) Phi
*  takes it in place of the Laplacian (A holds its five-point weights with
*  the face weights held, Curvature.h; the Jacobian adds their
*  derivative), and the row reaches the whole 5 x 5 block. In 1-D the parts
*  across the gradient are along y and the same all along the strip, so
*  they move nothing; the 1-D model has no such term (NullTermKernel).
*
*  The flux of each face is formed once from the two cells' common values,
*  so the term is in conservative form (AddConservative); A holds it as
*  K_f (sum of the weights times Phi) with Pi = (Pi/H) H and the substrate's
*  part on the diagonal over H, and the Marangoni part as K_f h_f with h_f
*  split between the two cells. A wall face carries nothing.
*
*  Copyright 2017-2026 Suguru Shiratori, Tokyo City University
*  SPDX-License-Identifier: Apache-2.0
**************************************************************************/

#ifndef _CORIOLIS_CROSS_KERNEL_INCLUDED_
#define _CORIOLIS_CROSS_KERNEL_INCLUDED_

#include <cmath>
#include "PhysicsTermBase.h"
#include "NonDimensionalNumbers.h"
#include "LubFields.h"
#include "GridTraits.h"
#include "Curvature.h"

#ifdef _DEF_YUZEN_
namespace yuzen{
#endif

//--------------------------------------------------------------------------
//  A term that is never switched on (the 1-D counterpart of a 2-D term).
//--------------------------------------------------------------------------
template<class T>
class NullTermKernel : public PhysicsTermBase<T>
{
public:
	typedef typename T::Grid      Grid;
	typedef typename T::Field     Field;
	typedef typename T::Boundary  Boundary;
	virtual void Build(Input::I_Physics &inp_phys, Grid *g, NonDimensionalNumbers *nonDim, Boundary *bc)
	{ (void)inp_phys; this->_G = g; this->_NonDim = nonDim; this->_boundary = bc; this->_enabled = false; }
	virtual void SetMatrixA(CRS_Matrix &crsA, const Field &field) { (void)crsA; (void)field; }
	virtual void SetJacobiMatrix(CRS_Matrix &crsJ, const Field &field) { (void)crsJ; (void)field; }
	virtual void CalVelocity(Field &field) { (void)field; }
protected:
	typedef typename T::Site      Site;
	typedef typename T::tAdjacent tAdjacent;
	typedef PhysicsFace::tEdge    tEdge;
	virtual void SetLinearCoef() {}
	virtual double NonlinearTerm(Site &s, tEdge te, const Field &f) { (void)s; (void)te; (void)f; return 0; }
	virtual double NonlinearJacobi(Site &s, tEdge te, tAdjacent ta, const Field &f) { (void)s; (void)te; (void)ta; (void)f; return 0; }
};


class CoriolisCrossKernel2D : public PhysicsTermBase<WM2D_Grid>
{
public:
	typedef WM2D_Grid             T;
	typedef T::Grid               Grid;
	typedef T::Site               Site;
	typedef T::Field              Field;
	typedef T::Boundary           Boundary;
	typedef PhysicsFace::tEdge    tEdge;

	CoriolisCrossKernel2D() : PhysicsTermBase<WM2D_Grid>() {}
	virtual ~CoriolisCrossKernel2D() {}

	virtual void Build(Input::I_Physics &inp_phys, Grid *g, NonDimensionalNumbers *nonDim, Boundary *bc)
	{
		this->_G = g;
		this->_NonDim = nonDim;
		this->_boundary = bc;
		_cap  = inp_phys.LaplacePressure.Enable;
		_grav = inp_phys.VerticalGravity.Enable;
		_dis  = inp_phys.DisjoiningPressure.Enable;
		_mar  = inp_phys.SolutoCapillarity.Enable;
		_fullK = _cap && nonDim->FullCurvature();
		_e2 = nonDim->CurvE2();
		this->_enabled = inp_phys.Centrifugal.Enable && inp_phys.Centrifugal.Coriolis
		              && (_cap || _grav || _dis || _mar);
		_Bo = _grav ? nonDim->Bo() : 0.0;
		_Dp = _dis ? nonDim->Dp() : 0.0;
		_hstar = nonDim->HStar();
		_n = inp_phys.DisjoiningPressure.ExponentN;
		_m = inp_phys.DisjoiningPressure.ExponentM;
		_MagM = _mar ? nonDim->As() * nonDim->Ma() / 2.0 : 0.0;
		T::SetExtent(this->_G, this->_Nx, this->_Ny);
	}

	virtual bool ConservativeForm() const { return this->_enabled; }

	virtual void SetMatrixA(CRS_Matrix &crsA, const Field &field)
	{
		if(!this->_enabled) return;
		Assemble(crsA, field, false);
	}
	virtual void SetJacobiMatrix(CRS_Matrix &crsJ, const Field &field)
	{
		if(!this->_enabled) return;
		Assemble(crsJ, field, true);
	}

	virtual void AddConservative(Vector<double> &y, const Vector<double> &x,
	                             const CRS_Matrix &crs, const Field &field) const
	{
		if(!this->_enabled) return;
		Grid *G = this->_G;
		const HFromVector hv(G, x);
#if defined(_OPENMP) || defined(OMP)
#pragma omp parallel for
#endif
		for(int ii = G->imin(); ii <= G->imax(); ii++)
		{
			Site st = G->template Of<Site>(ii);
			const int irow = T::Index(G, st);
			if( crs.IsBC(irow) ) continue;
			double r = 0;
			for(int d = 0; d < 4; ++d)
			{
				const double f = Flux(st, d, field, hv).Total() / T::Spacing(G, d/2);
				r += (d % 2 == 0) ? -f : f;
			}
			y[irow] += r;
		}
	}

	virtual double FaceFlux(Site &s, int d, const Field &field, const std::vector<Site> &svec)
	{
		(void)svec;
		if(!this->_enabled) return 0;
		const HFromField hf(field);
		return Flux(s, d, field, hf).Total() / T::Spacing(this->_G, d/2);
	}

	/** @brief Each part's velocity, added to the slot of its term (written before). */
	virtual void CalVelocity(Field &field)
	{
		if(!this->_enabled) return;
		Grid *G = this->_G;
		const HFromField hf(field);
#if defined(_OPENMP) || defined(OMP)
#pragma omp parallel for
#endif
		for(int ii = G->imin(); ii <= G->imax(); ii++)
		{
			Site st = G->template Of<Site>(ii);
			if(!T::InsideForVelocity(G, this->_Nx, this->_Ny, st)) continue;
			for(int a = 0; a < 2; ++a)
			{
				const FluxParts q = Flux(st, 2*a, field, hf);	// the low face of the axis
				const double h = T::FaceHeight(G, field, st, a);
				if(_cap)  T::AddFaceVel(G, field.UU().U_LaplacePressure(),    st, a, q.cap  / h);
				if(_grav) T::AddFaceVel(G, field.UU().U_VerticalGravity(),    st, a, q.grav / h);
				if(_dis)  T::AddFaceVel(G, field.UU().U_DisjoiningPressure(), st, a, q.dis  / h);
				if(_mar)  T::AddFaceVel(G, field.UU().U_SolutoCapillarity(),  st, a, q.mar  / h);
			}
		}
	}

protected:
	//  (the per-face contract of the other kernels is not used)
	virtual void SetLinearCoef() {}
	virtual double NonlinearTerm(Site &s, tEdge te, const Field &f) { (void)s; (void)te; (void)f; return 0; }
	virtual double NonlinearJacobi(Site &s, tEdge te, T::tAdjacent ta, const Field &f) { (void)s; (void)te; (void)ta; (void)f; return 0; }

private:
	bool _cap = false, _grav = false, _dis = false, _mar = false;
	double _Bo = 0, _Dp = 0, _hstar = 0.01, _n = 3, _m = 2, _MagM = 0;

	//  The film height from the field, or from a vector of film heights
	struct HFromField
	{
		const Field &f;
		explicit HFromField(const Field &ff) : f(ff) {}
		double operator()(Site &s) const { return f.HH(s); }
	};
	struct HFromVector
	{
		Grid *G; const Vector<double> &x;
		HFromVector(Grid *g, const Vector<double> &xx) : G(g), x(xx) {}
		double operator()(Site &s) const { return x[T::Index(G, s)]; }
	};

	//  The flux of one face along +axis, by part
	struct FluxParts
	{
		double cap = 0, grav = 0, dis = 0, mar = 0;
		double Total() const { return ((cap + grav) + dis) + mar; }
	};

	Site Shift(Site s, int ox, int oy) const
	{
		Grid *G = this->_G;
		for(; ox > 0; --ox) s = G->ShiftXp(s);
		for(; ox < 0; ++ox) s = G->ShiftXm(s);
		for(; oy > 0; --oy) s = G->ShiftYp(s);
		for(; oy < 0; ++oy) s = G->ShiftYm(s);
		return s;
	}

	double Pi(double h) const
	{
		if(h <= 0) return 0;
		const double r = _hstar / h;
		return std::pow(r, _n) - std::pow(r, _m);
	}
	double dPi(double h) const
	{
		if(h <= 0) return 0;
		const double r = _hstar / h;
		return -( _n*std::pow(r, _n) - _m*std::pow(r, _m) ) / h;
	}
	double PiPerH(double h) const { return (h <= 0) ? 0.0 : Pi(h) / h; }

	//  The geometry of face d of a row: the offsets of its low and high
	//  cells, the tangential unit offset, the weight of the tangential
	//  difference, and the sign of the potential part along +axis
	struct Geo
	{
		int lox, loy, hix, hiy, ux, uy;
		double wT, sgnK, sgnM;
	};
	Geo FaceGeo(int d) const
	{
		Geo g;
		const int n = d/2;
		g.lox = (d == 0) ? -1 : 0;  g.loy = (d == 2) ? -1 : 0;
		g.hix = g.lox + (n == 0 ? 1 : 0);  g.hiy = g.loy + (n == 1 ? 1 : 0);
		g.ux = (n == 1) ? 1 : 0;  g.uy = (n == 0) ? 1 : 0;
		g.wT = 1.0 / (4.0 * T::Spacing(this->_G, 1 - n));
		g.sgnK = (n == 0) ? 1.0 : -1.0;		// +(1/3) Dperp dPhi/dy on x, -(1/3) Dperp dPhi/dx on y
		g.sgnM = -g.sgnK;					// -(As Ma/2) ... dc/dy on x, + ... dc/dx on y
		return g;
	}

	//  The curvature at k of the values get: the full one (Curvature.h) with
	//  its derivatives by the 3 x 3 block if dK is given, or the five-point
	//  Laplacian
	bool _fullK = false;
	double _e2 = 0;
	template<class Get>
	double KAt(Site k, const Get &get, double dK[3][3], double Kw[3][3] = nullptr) const
	{
		if(!_fullK) return Lap(k, get);
		double v[3][3];
		auto sh = [this](Site q, int a, int sg) { return Shift(q, a == 0 ? sg : 0, a == 1 ? sg : 0); };
		curvature::Gather(k, 2, sh, get, v);
		return curvature::At(v, this->_G->dx(), this->_G->dy(), 2, _e2, dK, Kw);
	}
	//  With the full curvature at k: the five-point weights Kw of its faces
	//  (Curvature.h) applied to h and to s, and, jac, dK - Kw
	void FullParts(Site k, const Field &field, bool jac, double &kh, double &ks, double w[3][3]) const
	{
		double dK[3][3], Kw[3][3], hv[3][3], sv[3][3];
		auto ff = [&field](Site &q) { return field.HH(q) + field.SS(q); };
		KAt(k, ff, jac ? dK : nullptr, Kw);
		auto sh = [this](Site q, int a, int sg) { return Shift(q, a == 0 ? sg : 0, a == 1 ? sg : 0); };
		auto gh = [&field](Site &q) { return field.HH(q); };
		auto gs = [&field](Site &q) { return field.SS(q); };
		curvature::Gather(k, 2, sh, gh, hv);
		curvature::Gather(k, 2, sh, gs, sv);
		kh = ks = 0;
		for(int i = 0; i < 3; ++i)
			for(int j = 0; j < 3; ++j)
			{
				kh += Kw[i][j] * hv[i][j];
				ks += Kw[i][j] * sv[i][j];
				w[i][j] = jac ? dK[i][j] - Kw[i][j] : Kw[i][j];
			}
	}
	//  The five-point Laplacian at k of the values get
	template<class Get>
	double Lap(Site k, const Get &get) const
	{
		Grid *G = this->_G;
		const double dx = G->dx(), dy = G->dy();
		Site xp = G->ShiftXp(k), xm = G->ShiftXm(k), yp = G->ShiftYp(k), ym = G->ShiftYm(k);
		const double v = get(k);
		return (get(xp) - 2.0*v + get(xm)) / (dx*dx) + (get(yp) - 2.0*v + get(ym)) / (dy*dy);
	}

	//  The cells of the tangential difference, from the low cell L and the
	//  high cell H: L+u, H+u (weight +wT), L-u, H-u (weight -wT)
	void TCells(Site L, Site H, const Geo &g, Site c[4]) const
	{
		c[0] = Shift(L, g.ux, g.uy);  c[1] = Shift(H, g.ux, g.uy);
		c[2] = Shift(L, -g.ux, -g.uy); c[3] = Shift(H, -g.ux, -g.uy);
	}

	//  The flux of face d of st, by part, with the film from hget
	template<class HGet>
	FluxParts Flux(Site &st, int d, const Field &field, const HGet &hget) const
	{
		FluxParts q;
		const tEdge te = T::Dir(d);
		if(T::WallFace(this->_G, this->_boundary, this->_Nx, this->_Ny, st, te)) return q;
		const Geo g = FaceGeo(d);
		Site L = Shift(st, g.lox, g.loy), H = Shift(st, g.hix, g.hiy);
		const double hL = hget(L), hH = hget(H);
		const double cc = 0.5*(field.CC(L) + field.CC(H));
		const double mu = this->_NonDim->Viscosity(cc);
		Site c[4];
		TCells(L, H, g, c);
		const Mobility &mob = this->_NonDim->Mob();
		if(_cap || _grav || _dis)
		{
			const double K = g.sgnK * (mob.FacePerp(hL, hH) / mu) / 3.0;
			if(_cap)
			{
				const double sig = this->_NonDim->SurfaceTension(cc);
				auto fs = [&](Site &s) { return hget(s) + field.SS(s); };
				const double t = ((KAt(c[0], fs, nullptr) + KAt(c[1], fs, nullptr))
				                - (KAt(c[2], fs, nullptr) + KAt(c[3], fs, nullptr))) * g.wT;
				q.cap = K * (-sig * t);
			}
			if(_grav)
			{
				double f[4];
				for(int k = 0; k < 4; ++k) f[k] = hget(c[k]) + field.SS(c[k]);
				q.grav = K * (_Bo * (((f[0] + f[1]) - (f[2] + f[3])) * g.wT));
			}
			if(_dis)
			{
				double p[4];
				for(int k = 0; k < 4; ++k) p[k] = Pi(hget(c[k]));
				q.dis = K * (-_Dp * (((p[0] + p[1]) - (p[2] + p[3])) * g.wT));
			}
		}
		if(_mar)
		{
			const double tc = ((field.CC(c[0]) + field.CC(c[1])) - (field.CC(c[2]) + field.CC(c[3]))) * g.wT;
			const double hm = 0.5*(hL + hH);
			q.mar = g.sgnM * (_MagM / mu) * tc * mob.ShearPerp(hm) * hm;
		}
		return q;
	}

	//  A (jac = false) or what the Jacobian adds to A (jac = true). Every row
	//  touches the same 21 entries whatever the values (25, the whole 5 x 5
	//  block, with the full curvature), so that the structure of the matrix
	//  does not change.
	void Assemble(CRS_Matrix &crs, const Field &field, bool jac)
	{
		Grid *G = this->_G;
		const double dx = G->dx(), dy = G->dy();
		const Mobility &mob = this->_NonDim->Mob();
#if defined(_OPENMP) || defined(OMP)
#pragma omp parallel for
#endif
		for(int ii = G->imin(); ii <= G->imax(); ii++)
		{
			Site st = G->template Of<Site>(ii);
			const int irow = T::Index(G, st);
			if( crs.IsBC(irow) ) continue;
			double a[5][5];
			for(int i = 0; i < 5; ++i) for(int j = 0; j < 5; ++j) a[i][j] = 0;
			double diag = 0;
			const double hoo = field.HH(st);
			//  a[ox+2][oy+2] += v
			auto add = [&](int ox, int oy, double v) { a[ox+2][oy+2] += v; };
			for(int d = 0; d < 4; ++d)
			{
				const tEdge te = T::Dir(d);
				if(T::WallFace(G, this->_boundary, this->_Nx, this->_Ny, st, te)) continue;
				const Geo g = FaceGeo(d);
				const double rs = ((d % 2 == 0) ? -1.0 : 1.0) / T::Spacing(G, d/2);
				Site L = Shift(st, g.lox, g.loy), H = Shift(st, g.hix, g.hiy);
				const double hL = field.HH(L), hH = field.HH(H);
				const double cc = 0.5*(field.CC(L) + field.CC(H));
				const double mu = this->_NonDim->Viscosity(cc);
				//  the offsets of the four cells of the tangential difference
				const int cx[4] = {g.lox + g.ux, g.hix + g.ux, g.lox - g.ux, g.hix - g.ux};
				const int cy[4] = {g.loy + g.uy, g.hiy + g.uy, g.loy - g.uy, g.hiy - g.uy};
				const double w[4] = {g.wT, g.wT, -g.wT, -g.wT};
				if(_cap || _grav || _dis)
				{
					const double K = g.sgnK * (mob.FacePerp(hL, hH) / mu) / 3.0;
					const double sig = _cap ? this->_NonDim->SurfaceTension(cc) : 0.0;
					//  The potential at the four cells, and the substrate's part
					double phiTot = 0, phiS = 0;
					for(int k = 0; k < 4; ++k)
					{
						Site ck = Shift(st, cx[k], cy[k]);
						const double hk = field.HH(ck), sk = field.SS(ck);
						double ph = 0, ps = 0;
						if(_fullK)
						{
							//  the full curvature, Kw h + Kw s with the face
							//  weights held: A holds Kw on h, the substrate's
							//  part on the diagonal over H as below
							double kh, ks, wk[3][3];
							FullParts(ck, field, jac, kh, ks, wk);
							ph += -sig * kh;
							ps += -sig * ks;
							const double kw = rs * K * w[k];
							for(int i = 0; i < 3; ++i)
								for(int j = 0; j < 3; ++j)
									add(cx[k] + i - 1, cy[k] + j - 1, kw * (-sig) * wk[i][j]);
						}
						else if(_cap)
						{
							auto fh = [&](Site &s) { return field.HH(s); };
							auto fs = [&](Site &s) { return field.SS(s); };
							ph += -sig * Lap(ck, fh);
							ps += -sig * Lap(ck, fs);
						}
						if(_grav) { ph += _Bo * hk; ps += _Bo * sk; }
						if(_dis) ph += -_Dp * Pi(hk);
						phiTot += w[k] * (ph + ps);
						phiS   += w[k] * ps;
					}
					if(!jac)
					{
						for(int k = 0; k < 4; ++k)
						{
							const double kw = rs * K * w[k];
							if(_fullK) {}	// (entered with the potential above)
							else if(_cap)
							{
								add(cx[k], cy[k], kw * (-sig) * (-2.0/(dx*dx) - 2.0/(dy*dy)));
								add(cx[k]+1, cy[k], kw * (-sig) / (dx*dx));
								add(cx[k]-1, cy[k], kw * (-sig) / (dx*dx));
								add(cx[k], cy[k]+1, kw * (-sig) / (dy*dy));
								add(cx[k], cy[k]-1, kw * (-sig) / (dy*dy));
							}
							if(_grav) add(cx[k], cy[k], kw * _Bo);
							if(_dis)
							{
								Site ck = Shift(st, cx[k], cy[k]);
								add(cx[k], cy[k], kw * (-_Dp) * PiPerH(field.HH(ck)));
							}
						}
						//  the substrate's part on the diagonal, over H
						if(hoo != 0) diag += rs * K * phiS / hoo;
					}
					else
					{
						//  the derivative of the mobility
						const double dKL = g.sgnK * (mob.FacePerp_d1(hL, hH) / mu) / 3.0;
						const double dKH = g.sgnK * (mob.FacePerp_d1(hH, hL) / mu) / 3.0;
						add(g.lox, g.loy, rs * dKL * phiTot);
						add(g.hix, g.hiy, rs * dKH * phiTot);
						//  Pi' less the Pi/H that A holds
						if(_dis)
							for(int k = 0; k < 4; ++k)
							{
								Site ck = Shift(st, cx[k], cy[k]);
								const double hk = field.HH(ck);
								add(cx[k], cy[k], rs * K * w[k] * (-_Dp) * (dPi(hk) - PiPerH(hk)));
							}
						//  A holds the substrate's part as (.)/H H, a constant
						if(hoo != 0) diag -= rs * K * phiS / hoo;
					}
				}
				if(_mar)
				{
					double tc = 0;
					{
						double cv[4];
						for(int k = 0; k < 4; ++k) { Site ck = Shift(st, cx[k], cy[k]); cv[k] = field.CC(ck); }
						tc = ((cv[0] + cv[1]) - (cv[2] + cv[3])) * g.wT;
					}
					const double hm = 0.5*(hL + hH);
					const double cm = g.sgnM * (_MagM / mu) * tc;
					//  K h_m, h_m = (h_L + h_H)/2; the Jacobian adds K' h_m / 2 at each
					const double v = jac ? rs * cm * mob.dShearPerp(hm) * hm * 0.5
					                     : rs * cm * mob.ShearPerp(hm) * 0.5;
					add(g.lox, g.loy, v);
					add(g.hix, g.hiy, v);
				}
			}
			a[2][2] += diag;
			//  The 21 points, in a fixed order (the diagonal first, as Diag)
			crs.Diag(irow) += a[2][2];
			for(int oy = -2; oy <= 2; ++oy)
				for(int ox = -2; ox <= 2; ++ox)
				{
					if(ox == 0 && oy == 0) continue;
					if(!_fullK && (ox == 2 || ox == -2) && (oy == 2 || oy == -2)) continue;
					crs(irow, T::Index(G, Shift(st, ox, oy))) += a[ox+2][oy+2];
				}
		}
	}

	CoriolisCrossKernel2D(const CoriolisCrossKernel2D&);
	void operator=(const CoriolisCrossKernel2D&);
};

#ifdef _DEF_YUZEN_
}	// END: namespace yuzen
#endif

#endif //_CORIOLIS_CROSS_KERNEL_INCLUDED_
