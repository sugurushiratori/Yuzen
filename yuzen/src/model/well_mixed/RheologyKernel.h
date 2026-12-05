/**************************************************************************
*  Yuzen - thin liquid film flow solver (lubrication approximation)
*
*  RheologyKernel.h : the stress state of each face and cell, and the
*                     factors a generalized Newtonian viscosity puts on the
*                     mobilities there ([Fluid.Rheology]; Rheology.h)
*
*  The flux of every term is the Newtonian one with mu/f_G in place of mu
*  (f_T for the Marangoni flux); f_G and f_T are those of the stress
*  profile tau = T + G zeta of the face (Rheology.h), with
*
*      G = sigma_f grad lap(H + S) - Bo grad(H + S) + Dp grad Pi(H)
*          + SpRef [f2 r + f1 (r_y, -r_x)] + Pg,      T = As Ma grad c,
*
*  dimensionless as the kernels have them (the capillary pressure's flux is
*  H^3 G/(3 mu) with the first part, and so on). The component of G and T
*  normal to a face is the difference across it, the one along it (2-D)
*  the mean of the central differences of its two cells (the stencil of
*  CoriolisCrossKernel2D), with the Laplacian of each cell from its five
*  points; H is the mean of the two cells. A cell has the means of its
*  faces. The side sink of the centrifugal term (CentrifugalKernel::
*  SideCoef) follows: on a 1-D strip d(q_y)/dy = K2 dG_y/dy, f_G of the cell
*  in place of 1; with a frozen arm q_r/r0 + (dq_r/dG) . dG/dr, the second
*  the tangent of the flux, in place of the Newtonian 1 + 1.
*
*  The kernel is registered first: its SetMatrixA fills the table for the
*  film A is formed at, and touches the entries its Jacobian adds (21
*  points in 2-D, 5 in 1-D) so that the structure of the matrix does not
*  change. The Jacobian of the other terms takes the factors as constants;
*  SetJacobiMatrix adds what their change with the film gives, sum over
*  the faces of (the face's flux / f) df/dh_k, and the same for the side
*  sink, f differentiated through the dual numbers of Rheology.h.
*
*  Copyright 2017-2026 Suguru Shiratori, Tokyo City University
*  SPDX-License-Identifier: Apache-2.0
**************************************************************************/

#ifndef _RHEOLOGY_KERNEL_INCLUDED_
#define _RHEOLOGY_KERNEL_INCLUDED_

#include <cmath>
#include <vector>
#include "PhysicsTermBase.h"
#include "NonDimensionalNumbers.h"
#include "Rheology.h"
#include "RheoFaceTable.h"
#include "Curvature.h"

#ifdef _DEF_YUZEN_
namespace yuzen{
#endif

template<class T>
class RheologyKernel : public PhysicsTermBase<T>
{
public:
	typedef typename T::Grid      Grid;
	typedef typename T::Site      Site;
	typedef typename T::Field     Field;
	typedef typename T::Boundary  Boundary;
	typedef typename T::tAdjacent tAdjacent;
	typedef PhysicsFace::tEdge    tEdge;

	RheologyKernel() : PhysicsTermBase<T>() {}
	virtual ~RheologyKernel() {}

	virtual void Build(Input::I_Physics &inp_phys, Grid *g, NonDimensionalNumbers *nonDim, Boundary *bc)
	{
		this->_G = g;
		this->_NonDim = nonDim;
		this->_boundary = bc;
		this->_enabled = nonDim->Rheo().On();
		_table.on = this->_enabled;
		_cap  = inp_phys.LaplacePressure.Enable;
		_fullK = nonDim->FullCurvature();
		_grav = inp_phys.VerticalGravity.Enable;
		_dis  = inp_phys.DisjoiningPressure.Enable;
		_par  = inp_phys.HorizontalGravity.Enable;
		_cf   = inp_phys.Centrifugal.Enable;
		_mar  = inp_phys.SolutoCapillarity.Enable;
		_n = inp_phys.DisjoiningPressure.ExponentN;
		_m = inp_phys.DisjoiningPressure.ExponentM;
		for(int a = 0; a < 2; ++a)
		{
			_cnt[a] = (a < (int)inp_phys.Centrifugal.RotationAxis.size() ? inp_phys.Centrifugal.RotationAxis[a] : 0.0)
			        / nonDim->ExtentScale();
			_arm[a] = 0;
		}
		_frozen = inp_phys.Centrifugal.ArmSet;
		if(_frozen)
		{
			const double r0 = inp_phys.Centrifugal.Arm / nonDim->ExtentScale();
			const double phi = (T::nAxis == 1) ? 0.0 : inp_phys.Centrifugal.ArmDirection;
			_arm[0] = r0 * std::cos(phi);
			_arm[1] = r0 * std::sin(phi);
		}
		T::SetExtent(this->_G, this->_Nx, this->_Ny);
	}

	/** @brief The table the other terms read (SetRheology). */
	const RheoFaceTable<T> *Table() const { return &_table; }
	/** @brief The terms driven by a forcing and the Marangoni term, for the Jacobian. */
	void SetTerms(const std::vector<PhysicsTermBase<T>*> &g, PhysicsTermBase<T> *t, PhysicsTermBase<T> *cf)
	{ _gTerms = g; _tTerm = t; _cfTerm = cf; }

	/** @brief Fill the table from the film of field. */
	void Update(const Field &field) const
	{
		if(!this->_enabled) return;
		Size();
		Grid *G = this->_G;
		//  The factors depend on h, s and c and on the rate of the moment
		//  (the body forces of a schedule): with all of those as they were at
		//  the last update, the table stands (Update is asked for at every
		//  assembly and before each pass over the face fluxes, often of the
		//  same field)
		{
			const size_t n = (size_t)(G->imax() + 1);
			bool same = (_key.size() == 3*n + 2);
			if(!same) _key.assign(3*n + 2, 0.0);
			auto put = [&](size_t i, double v) { if(same && !(_key[i] == v) && !(std::isnan(v) && std::isnan(_key[i]))) same = false; _key[i] = v; };
			for(int ii = G->imin(); ii <= G->imax(); ii++)
			{
				Site st = G->template Of<Site>(ii);
				const size_t i = 3*(size_t)ii;
				put(i, field.HH(st)); put(i + 1, field.SS(st)); put(i + 2, field.CC(st));
			}
			put(3*n, this->_NonDim->SpinF2()); put(3*n + 1, this->_NonDim->SpinF1());
			if(same && _keyValid) return;
			_keyValid = true;
		}
#if defined(_OPENMP) || defined(OMP)
#pragma omp parallel for
#endif
		for(int ii = G->imin(); ii <= G->imax(); ii++)
		{
			Site st = G->template Of<Site>(ii);
			if(G->CheckGhost(st) != Grid::Inside) continue;
			const int irow = T::Index(G, st);
			for(int a = 0; a < T::nAxis; ++a)
			{
				//  the high face; the low one too where the cell below is a ghost
				FaceState fs;
				Face(st, a, field, fs, nullptr);
				_table.fG[a][irow] = fs.fG; _table.fT[a][irow] = fs.fT;
				Site lo = T::Adj(G, st, T::Dir(2*a));
				if(G->CheckGhost(lo) != Grid::Inside)
				{
					Face(lo, a, field, fs, nullptr);
					const int r = T::Index(G, lo);
					_table.fG[a][r] = fs.fG; _table.fT[a][r] = fs.fT;
				}
			}
			_table.side[irow] = _cf ? SideS<double>(st, field) : 1.0;
		}
	}

	virtual void SetMatrixA(CRS_Matrix &crsA, const Field &field)
	{
		if(!this->_enabled) return;
		Update(field);
		Grid *G = this->_G;
		for(int ii = G->imin(); ii <= G->imax(); ii++)
		{
			Site st = G->template Of<Site>(ii);
			const int irow = T::Index(G, st);
			if( crsA.IsBC(irow) ) continue;
			crsA.Diag(irow) += 0.0;
			ForStencil(st, [&](int col) { crsA(irow, col) += 0.0; });
		}
	}

	virtual void SetJacobiMatrix(CRS_Matrix &crsJ, const Field &field)
	{
		if(!this->_enabled) return;
		Grid *G = this->_G;
		std::vector<Site> svec(this->_n_stencil);
		for(int ii = G->imin(); ii <= G->imax(); ii++)
		{
			Site st = G->template Of<Site>(ii);
			const int irow = T::Index(G, st);
			if( crsJ.IsBC(irow) ) continue;
			G->SetSite(svec, st);
			Lin acc;
			for(int d = 0; d < T::nDir; ++d)
			{
				double FG = 0, FT = 0;
				for(size_t k = 0; k < _gTerms.size(); ++k)
					if(_gTerms[k]->Enabled()) FG += _gTerms[k]->FaceFlux(st, d, field, svec);
				if(_tTerm && _tTerm->Enabled()) FT = _tTerm->FaceFlux(st, d, field, svec);
				if(FG == 0 && FT == 0) continue;
				Site lo = (d % 2 == 0) ? T::Adj(G, st, T::Dir(d)) : st;
				FaceState fs;
				Lin lin;
				Face(lo, d/2, field, fs, &lin);
				//  the flux over its factor, times the derivative of the factor,
				//  with the sign the row takes the face with
				const double sg = (d % 2 == 0) ? -1.0 : 1.0;
				const double cG = (fs.fG != 0) ? sg * FG / fs.fG : 0.0;
				const double cT = (fs.fT != 0) ? sg * FT / fs.fT : 0.0;
				for(size_t e = 0; e < lin.col.size(); ++e)
				{
					const int j = lin.comp[e];
					acc.Add(lin.col[e], 0, cG * fs.dfG[j] * lin.du[e] + cT * fs.dfT[j] * lin.du[e]);
				}
			}
			//  the side sink: Mag(0) h^3/mu dS/dh_k
			if(_cf && _cfTerm && _cfTerm->Enabled() && _cfTerm->SideRate(st, field) != 0)
			{
				const double hoo = field.HH(st);
				const double base = (this->_NonDim->SpRef() / 3.0) * hoo*hoo*hoo / this->_NonDim->Viscosity(field.CC(st));
				SideDerivative(st, field, base, acc);
			}
			for(size_t e = 0; e < acc.col.size(); ++e)
			{
				if(acc.col[e] == irow) crsJ.Diag(irow) += acc.du[e];
				else crsJ(irow, acc.col[e]) += acc.du[e];
			}
		}
	}

	virtual void CalVelocity(Field &field) { Update(field); }

protected:
	virtual void SetLinearCoef() {}
	virtual double NonlinearTerm(Site &s, tEdge te, const Field &f) { (void)s; (void)te; (void)f; return 0; }
	virtual double NonlinearJacobi(Site &s, tEdge te, tAdjacent ta, const Field &f) { (void)s; (void)te; (void)ta; (void)f; return 0; }

private:
	mutable RheoFaceTable<T> _table;	// filled by Update, from const passes too
	std::vector<PhysicsTermBase<T>*> _gTerms;
	PhysicsTermBase<T> *_tTerm = nullptr, *_cfTerm = nullptr;
	bool _fullK = false;	// the full curvature (Curvature.h) in the potential
	//  The state the table was last updated for (Update): h, s, c of every
	//  site and the rate factors of the schedule
	mutable std::vector<double> _key;
	mutable bool _keyValid = false;
	bool _cap = false, _grav = false, _dis = false, _par = false, _cf = false, _mar = false;
	bool _frozen = false;
	double _n = 3, _m = 2;
	double _cnt[2] = {0, 0}, _arm[2] = {0, 0};

	//  A sparse row: entries (column, component, value); Add sums by column
	struct Lin
	{
		std::vector<int> col, comp;
		std::vector<double> du;
		void Add(int c, int j, double v)
		{
			for(size_t e = 0; e < col.size(); ++e)
				if(col[e] == c && comp[e] == j) { du[e] += v; return; }
			col.push_back(c); comp.push_back(j); du.push_back(v);
		}
	};

	struct FaceState
	{
		double H = 0, Tv[2] = {0, 0}, Gv[2] = {0, 0};
		double fG = 1, fT = 1, dfG[2] = {0, 0}, dfT[2] = {0, 0};	// d/du
	};

	void Size() const
	{
		Grid *G = this->_G;
		int n = 0;
		for(Site s = G->template First<Site>(); s != G->template Last<Site>(); ++s)
			n = std::max(n, T::Index(G, s) + 1);
		if((int)_table.side.size() == n) return;
		for(int a = 0; a < 2; ++a) { _table.fG[a].assign(n, 1.0); _table.fT[a].assign(n, 1.0); }
		_table.side.assign(n, 1.0);
	}

	Site Nb(Site s, int axis, int sgn) const { return T::Adj(this->_G, s, T::Dir(2*axis + (sgn > 0 ? 1 : 0))); }

	//  Every column the Jacobian of a row may touch: the 5 x 5 block
	//  without its corners in 2-D, five points in 1-D
	template<class F>
	void ForStencil(Site st, F f) const
	{
		Grid *G = this->_G;
		if(T::nAxis == 1)
		{
			for(int o = -2; o <= 2; ++o)
			{
				if(o == 0) continue;
				Site s = st;
				for(int k = 0; k < (o > 0 ? o : -o); ++k) s = Nb(s, 0, o);
				f(T::Index(G, s));
			}
			return;
		}
		for(int oy = -2; oy <= 2; ++oy)
			for(int ox = -2; ox <= 2; ++ox)
			{
				if(ox == 0 && oy == 0) continue;
				//  (the corners too with the full curvature: the tangential
				//  difference of K at a cell reaches its 3 x 3 block)
				if(!(_fullK && _cap) && (ox == 2 || ox == -2) && (oy == 2 || oy == -2)) continue;
				Site s = st;
				for(int k = 0; k < (ox > 0 ? ox : -ox); ++k) s = Nb(s, 0, ox);
				for(int k = 0; k < (oy > 0 ? oy : -oy); ++k) s = Nb(s, 1, oy);
				f(T::Index(G, s));
			}
	}

	double Pi(double h) const
	{
		if(h <= 0) return 0;
		const double r = this->_NonDim->HStar() / h;
		return std::pow(r, _n) - std::pow(r, _m);
	}
	double dPi(double h) const
	{
		if(h <= 0) return 0;
		const double r = this->_NonDim->HStar() / h;
		return -( _n*std::pow(r, _n) - _m*std::pow(r, _m) ) / h;
	}

	//  The potential part of the forcing at cell k, p = sigma lap(H+S) -
	//  Bo (H+S) + Dp Pi(H) (its gradient is G's), with sigma that of the
	//  face; lin (if given) collects dp/dh, times w, into component j
	double Pot(Site k, double sig, const Field &field, double w, int j, Lin *lin) const
	{
		Grid *G = this->_G;
		double p = 0;
		const double hk = field.HH(k), sk = field.SS(k);
		if(_cap && _fullK)
		{
			//  the full curvature of the 3 x 3 block about k
			double v[3][3], dK[3][3];
			auto sh = [this](Site q, int a, int sg) { return Nb(q, a, sg); };
			auto fv = [&field](Site q) { return field.HH(q) + field.SS(q); };
			curvature::Gather(k, (int)T::nAxis, sh, fv, v);
			const double dx = T::Spacing(G, 0), dy = (T::nAxis > 1) ? T::Spacing(G, 1) : dx;
			p += sig * curvature::At(v, dx, dy, (int)T::nAxis, this->_NonDim->CurvE2(), lin ? dK : nullptr);
			if(lin)
				for(int i = 0; i < 3; ++i)
					for(int jj = 0; jj < 3; ++jj)
					{
						if(T::nAxis < 2 && jj != 1) continue;
						Site q = k;
						if(i != 1) q = Nb(q, 0, i - 1);
						if(jj != 1) q = Nb(q, 1, jj - 1);
						lin->Add(T::Index(G, q), j, w*sig*dK[i][jj]);
					}
		}
		else if(_cap)
		{
			double lap = 0, cdiag = 0;
			for(int a = 0; a < T::nAxis; ++a)
			{
				const double dd = T::Spacing(G, a); const double r2 = 1.0 / (dd*dd);
				Site p1 = Nb(k, a, +1), m1 = Nb(k, a, -1);
				lap += ((field.HH(p1) + field.SS(p1)) - 2.0*(hk + sk) + (field.HH(m1) + field.SS(m1))) * r2;
				if(lin) { lin->Add(T::Index(G, p1), j, w*sig*r2); lin->Add(T::Index(G, m1), j, w*sig*r2); }
				cdiag -= 2.0 * r2;
			}
			p += sig * lap;
			if(lin) lin->Add(T::Index(G, k), j, w*sig*cdiag);
		}
		if(_grav)
		{
			p -= this->_NonDim->Bo() * (hk + sk);
			if(lin) lin->Add(T::Index(G, k), j, -w*this->_NonDim->Bo());
		}
		if(_dis)
		{
			p += this->_NonDim->Dp() * Pi(hk);
			if(lin) lin->Add(T::Index(G, k), j, w*this->_NonDim->Dp()*dPi(hk));
		}
		return p;
	}

	//  The body forces at the point (x, y) (y unused in 1-D)
	void Body(double x, double y, double g[2]) const
	{
		g[0] = g[1] = 0;
		if(_cf)
		{
			double rx, ry;
			if(_frozen) { rx = _arm[0]; ry = (T::nAxis > 1) ? _arm[1] : 0.0; }
			else        { rx = x - _cnt[0]; ry = (T::nAxis > 1) ? y - _cnt[1] : 0.0; }
			const double sp = this->_NonDim->SpRef(), f2 = this->_NonDim->SpinF2(), f1 = this->_NonDim->SpinF1();
			g[0] += sp * (f2*rx + f1*ry);
			//  (in 1-D too: across the strip the Euler force has a stress of
			//  its own, which the viscosity of a generalized Newtonian
			//  liquid feels)
			g[1] += sp * (f2*ry - f1*rx);
		}
		if(_par)
		{
			g[0] += this->_NonDim->Pgx();
			if(T::nAxis > 1) g[1] += this->_NonDim->Pgy();
		}
	}

	//  The state of the face between lo and its high neighbor along axis
	//  n, its factors, and (lin given) their derivatives by u = H G and the
	//  derivatives of u by the film, in lin (column, component of u, value)
	void Face(Site lo, int n, const Field &field, FaceState &fs, Lin *lin) const
	{
		Grid *G = this->_G;
		const tEdge te = T::Dir(2*n + 1);
		Site hi = Nb(lo, n, +1);
		const double dn = T::Spacing(G, n);
		const double hl = field.HH(lo), hh = field.HH(hi);
		const double cc = 0.5*(field.CC(lo) + field.CC(hi));
		const double sig = _cap ? this->_NonDim->SurfaceTension(cc) : 0.0;
		const double asma = _mar ? this->_NonDim->As() * this->_NonDim->Ma() : 0.0;
		fs.H = 0.5*(hl + hh);
		//  normal: component n
		Lin lg;		// dG/dh, by component of G
		double Gn = (Pot(hi, sig, field, 1.0/dn, n, lin ? &lg : nullptr)
		           - Pot(lo, sig, field, -1.0/dn, n, lin ? &lg : nullptr)) / dn;
		//  (Pot's lin weights carry the sign and the 1/dn already)
		double Tn = asma * (field.CC(hi) - field.CC(lo)) / dn;
		double Gt = 0, Tt = 0;
		const int t = 1 - n;
		if(T::nAxis > 1)
		{
			const double wT = 1.0 / (4.0 * T::Spacing(G, t));
			Site A = Nb(lo, t, +1), B = Nb(hi, t, +1), C = Nb(lo, t, -1), D = Nb(hi, t, -1);
			Lin *lp = lin ? &lg : nullptr;
			Gt = ((Pot(A, sig, field, wT, t, lp) + Pot(B, sig, field, wT, t, lp))
			    - (Pot(C, sig, field, -wT, t, lp) + Pot(D, sig, field, -wT, t, lp))) * wT;
			Tt = asma * (((field.CC(A) + field.CC(B)) - (field.CC(C) + field.CC(D))) * wT);
		}
		//  the body forces at the face's centre
		double b[2];
		{
			const double xf = T::FaceCoord(G, lo, te);
			const double xc = (T::nAxis > 1) ? T::CrossCoord(G, lo, te) : 0.0;
			if(n == 0) Body(xf, xc, b); else Body(xc, xf, b);
		}
		fs.Gv[n] = Gn + b[n];
		fs.Tv[n] = Tn;
		if(T::nAxis > 1) { fs.Gv[t] = Gt + b[t]; fs.Tv[t] = Tt; }
		else fs.Gv[1] = b[1];
		Factors(fs, this->_NonDim->Viscosity(cc), lin != nullptr);
		if(lin)
		{
			//  du_j/dh_k = H dG_j/dh_k + G_j dH/dh_k
			for(size_t e = 0; e < lg.col.size(); ++e) lin->Add(lg.col[e], lg.comp[e], fs.H * lg.du[e]);
			for(int j = 0; j < 2; ++j)
			{
				if(fs.Gv[j] == 0) continue;
				lin->Add(T::Index(G, lo), j, 0.5 * fs.Gv[j]);
				lin->Add(T::Index(G, hi), j, 0.5 * fs.Gv[j]);
			}
		}
	}

	void Factors(FaceState &fs, double mu0hat, bool deriv) const
	{
		const Rheology &rh = this->_NonDim->Rheo();
		if(!deriv)
		{
			double Tv[2] = {fs.Tv[0], fs.Tv[1]}, u[2] = {fs.H*fs.Gv[0], fs.H*fs.Gv[1]}, I1, I2;
			rh.Integrals(Tv, u, 2, mu0hat, I1, I2);
			fs.fG = 3.0*I2; fs.fT = 2.0*I1;
			return;
		}
		typedef Dual<double, 2> D;
		D Tv[2] = {D(fs.Tv[0]), D(fs.Tv[1])};
		D u[2] = {D::Var(fs.H*fs.Gv[0], 0), D::Var(fs.H*fs.Gv[1], 1)};
		D I1, I2;
		rh.Integrals(Tv, u, 2, mu0hat, I1, I2);
		fs.fG = 3.0*I2.v; fs.fT = 2.0*I1.v;
		for(int j = 0; j < 2; ++j) { fs.dfG[j] = 3.0*I2.d[j]; fs.dfT[j] = 2.0*I1.d[j]; }
	}

	//  The state of a cell: the means of its faces (lin: their derivatives,
	//  halved), H its own
	void Cell(Site st, const Field &field, double &H, double Tv[2], double Gv[2], Lin *lin) const
	{
		H = field.HH(st);
		Tv[0] = Tv[1] = Gv[0] = Gv[1] = 0;
		for(int a = 0; a < T::nAxis; ++a)
			for(int side = 0; side < 2; ++side)
			{
				Site lo = side ? st : Nb(st, a, -1);
				FaceState fs;
				Lin lf;
				FaceForcing(lo, a, field, fs, lin ? &lf : nullptr);
				Gv[a] += 0.5 * fs.Gv[a];
				Tv[a] += 0.5 * fs.Tv[a];
				if(lin) for(size_t e = 0; e < lf.col.size(); ++e) if(lf.comp[e] == a) lin->Add(lf.col[e], a, 0.5 * lf.du[e]);
			}
		if(T::nAxis == 1)
		{
			double x, y, b[2];
			T::SiteXY(this->_G, st, x, y);
			Body(x, 0.0, b);
			Gv[1] = b[1];
		}
	}
	//  Face() without the factors: the normal components and dG_n/dh
	void FaceForcing(Site lo, int n, const Field &field, FaceState &fs, Lin *lg) const
	{
		Grid *G = this->_G;
		const tEdge te = T::Dir(2*n + 1);
		Site hi = Nb(lo, n, +1);
		const double dn = T::Spacing(G, n);
		const double cc = 0.5*(field.CC(lo) + field.CC(hi));
		const double sig = _cap ? this->_NonDim->SurfaceTension(cc) : 0.0;
		const double asma = _mar ? this->_NonDim->As() * this->_NonDim->Ma() : 0.0;
		const double Gn = (Pot(hi, sig, field, 1.0/dn, n, lg) - Pot(lo, sig, field, -1.0/dn, n, lg)) / dn;
		double b[2];
		const double xf = T::FaceCoord(G, lo, te);
		const double xc = (T::nAxis > 1) ? T::CrossCoord(G, lo, te) : 0.0;
		if(n == 0) Body(xf, xc, b); else Body(xc, xf, b);
		fs.Gv[n] = Gn + b[n];
		fs.Tv[n] = asma * (field.CC(hi) - field.CC(lo)) / dn;
	}

	//  The side sink of a cell over Mag(0) h^3/mu, as a function of u
	//  (S the number type: double, or a dual for its derivative)
	template<class S>
	S SideOf(const double Tv[2], const S u[2], double mu0hat) const
	{
		const Rheology &rh = this->_NonDim->Rheo();
		const double f2 = this->_NonDim->SpinF2(), f1 = this->_NonDim->SpinF1();
		typedef Dual<S, 2> D;
		if(!_frozen)
		{
			//  the 1-D strip (2-D without a frozen arm has no side sink):
			//  d(q_y)/dy = (dq_y/dG) . dG/dy, dG/dy = SpRef (f1, f2), over
			//  Mag(0) h^3/mu: 3 [u_y (grad I2 . (f1, f2)) + I2 f2] (T_y = 0)
			D Td[2] = {D(Tv[0]), D(Tv[1])};
			D ud[2];
			ud[0] = D::Var(u[0], 0); ud[1] = D::Var(u[1], 1);
			D I1, I2;
			rh.Integrals(Td, ud, 2, mu0hat, I1, I2);
			return 3.0 * (u[1] * (I2.d[0]*f1 + I2.d[1]*f2) + I2.v * f2);
		}
		//  q_r/r0 + (dq/dG) . dG/dr over Mag(0) h^3/mu:
		//  3 I2 f2 + 3 [T_r (grad I1 . d) + u_r (grad I2 . d) + I2 d_r],
		//  d = f2 e_r - f1 e_theta, grad by u
		D Td[2] = {D(Tv[0]), D(Tv[1])};
		D ud[2];
		ud[0] = D::Var(u[0], 0); ud[1] = D::Var(u[1], 1);
		D I1, I2;
		rh.Integrals(Td, ud, 2, mu0hat, I1, I2);
		const double r0 = std::sqrt(_arm[0]*_arm[0] + _arm[1]*_arm[1]);
		const double er[2] = {r0 > 0 ? _arm[0]/r0 : 1.0, r0 > 0 ? _arm[1]/r0 : 0.0};
		const double et[2] = {-er[1], er[0]};
		const double dv[2] = {f2*er[0] - f1*et[0], f2*er[1] - f1*et[1]};
		const S Tr = S(Tv[0]*er[0] + Tv[1]*er[1]);
		const S ur = u[0]*er[0] + u[1]*er[1];
		const S dr = S(dv[0]*er[0] + dv[1]*er[1]);
		const S g1 = I1.d[0]*dv[0] + I1.d[1]*dv[1];
		const S g2 = I2.d[0]*dv[0] + I2.d[1]*dv[1];
		return (3.0*f2) * I2.v + 3.0 * ((Tr*g1 + ur*g2) + I2.v*dr);
	}

	template<class S>
	double SideS(Site st, const Field &field) const
	{
		double H, Tv[2], Gv[2];
		Cell(st, field, H, Tv, Gv, nullptr);
		const double u[2] = {H*Gv[0], H*Gv[1]};
		return SideOf<double>(Tv, u, this->_NonDim->Viscosity(field.CC(st)));
	}

	//  base dS/dh_k into acc
	void SideDerivative(Site st, const Field &field, double base, Lin &acc) const
	{
		double H, Tv[2], Gv[2];
		Lin lg;
		Cell(st, field, H, Tv, Gv, &lg);
		typedef Dual<double, 2> D;
		D u[2] = {D::Var(H*Gv[0], 0), D::Var(H*Gv[1], 1)};
		const D s = SideOf<D>(Tv, u, this->_NonDim->Viscosity(field.CC(st)));
		//  du_j/dh_k = H dG_j/dh_k (+ G_j at the cell itself)
		for(size_t e = 0; e < lg.col.size(); ++e) acc.Add(lg.col[e], 0, base * s.d[lg.comp[e]] * H * lg.du[e]);
		for(int j = 0; j < 2; ++j) acc.Add(T::Index(this->_G, st), 0, base * s.d[j] * Gv[j]);
	}
};

#ifdef _DEF_YUZEN_
}	// END: namespace yuzen
#endif

#endif //_RHEOLOGY_KERNEL_INCLUDED_
