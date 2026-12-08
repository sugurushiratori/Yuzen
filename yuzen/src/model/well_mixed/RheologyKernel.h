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
*  points in 2-D, 5 in 1-D; the terms' own stencil first) while the
*  structure of the matrix is open. The Jacobian of the other terms takes
*  the factors as constants; SetJacobiMatrix adds what their change with
*  the film gives, sum over the faces of (the face's flux / f) df/dh_k,
*  and the same for the side sink, the derivatives of f those of the same
*  quadrature (Rheology::Integrals1, Integrals2).
*
*  Each state is worked out once (Update, when h, s, c or the rate factors
*  change): the potential of every cell, then every face from those, then
*  the side sink of every cell from its faces; the derivatives the
*  Jacobian needs come with the update that the assembly of A asks for
*  (or with the Jacobian, where that state was first met without them).
*  The Jacobian of a row sums, by cell,
*  the weights its faces put on the derivative of that cell's potential
*  and spreads them over the cell's stencil once.
*
*  Copyright 2017-2026 Suguru Shiratori, Tokyo City University
*  SPDX-License-Identifier: Apache-2.0
**************************************************************************/

#ifndef _RHEOLOGY_KERNEL_INCLUDED_
#define _RHEOLOGY_KERNEL_INCLUDED_

#include <cmath>
#include <cstdint>
#include <cstring>
#include <stdexcept>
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

	/**
	 * @brief Fill the table from the film of field; with deriv, with the
	 *        derivatives the Jacobian that follows the assembly of A needs
	 *        (those of the factors of the faces and of the side sink).
	 */
	void Update(const Field &field, bool deriv = false) const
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
		//  A new state: the potential of every cell a face reads, once, then
		//  each face once, then the side sink of each cell from its faces
		++_gen;
		const int np = (int)_potSites.size();
#if defined(_OPENMP) || defined(OMP)
#pragma omp parallel for
#endif
		for(int i = 0; i < np; ++i) PotCompute(_potSites[i], field);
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
				const FaceC &fh = FaceCompute(st, a, field, deriv);
				_table.fG[a][irow] = fh.fG; _table.fT[a][irow] = fh.fT;
				Site lo = T::Adj(G, st, T::Dir(2*a));
				if(G->CheckGhost(lo) != Grid::Inside)
				{
					const FaceC &fl = FaceCompute(lo, a, field, deriv);
					const int r = T::Index(G, lo);
					_table.fG[a][r] = fl.fG; _table.fT[a][r] = fl.fT;
				}
			}
		}
		//  the side sink: on a 1-D strip, or with a frozen arm (the cells of a
		//  2-D film about an axis have none, and keep 1)
		if(!(_cf && (T::nAxis == 1 || _frozen))) return;
#if defined(_OPENMP) || defined(OMP)
#pragma omp parallel for
#endif
		for(int ii = G->imin(); ii <= G->imax(); ii++)
		{
			Site st = G->template Of<Site>(ii);
			if(G->CheckGhost(st) != Grid::Inside) continue;
			_table.side[T::Index(G, st)] = CellCompute(st, field, deriv).s;
		}
	}

	virtual void SetMatrixA(CRS_Matrix &crsA, const Field &field)
	{
		if(!this->_enabled) return;
		Update(field, true);
		//  the entries the Jacobian adds, while the structure is open (they
		//  stay once it is fixed)
		//  (the points of the terms' own stencil first, in its order, so that
		//  the entries those terms look up come first in the row)
		if(!crsA.Building()) return;
		Grid *G = this->_G;
		std::vector<Site> svec(this->_n_stencil);
		for(int ii = G->imin(); ii <= G->imax(); ii++)
		{
			Site st = G->template Of<Site>(ii);
			const int irow = T::Index(G, st);
			if( crsA.IsBC(irow) ) continue;
			crsA.Diag(irow) += 0.0;
			G->SetSite(svec, st);
			for(int k = 0; k < this->_n_stencil; ++k) crsA(irow, T::Index(G, svec[k])) += 0.0;
			ForStencil(st, [&](int col) { crsA(irow, col) += 0.0; });
		}
	}

	//  The Jacobian of the other terms takes the factors as constants; this
	//  adds, for each row, sum over its faces of (the face's flux / f)
	//  df/du du/dh_k, and the same for the side sink. du/dh is H dG/dh +
	//  G dH/dh; dG/dh is a sum over the cells the face's G reads of a
	//  weight times dp/dh of the cell, p the cell's potential, so the row
	//  first sums the weights by cell (sigma, that of the face, apart:
	//  dp/dh = sigma dL/dh + dR/dh) and then spreads each cell's sums over
	//  the stencil of its dp/dh.
	virtual void SetJacobiMatrix(CRS_Matrix &crsJ, const Field &field)
	{
		if(!this->_enabled) return;
		Update(field);
		Grid *G = this->_G;
		std::vector<Site> svec(this->_n_stencil);
		++_jgen;
		const bool cap = _cap;
		const bool sink = _cf && _cfTerm && _cfTerm->Enabled() && (T::nAxis == 1 || _frozen);
		//  First every face with the derivatives of its factors and the other
		//  terms' fluxes through it, and every side sink with its derivatives,
		//  each by the cell that owns it (as Update), so that the rows below
		//  only read
#if defined(_OPENMP) || defined(OMP)
#pragma omp parallel firstprivate(svec)
		{
#pragma omp for
#endif
			for(int ii = G->imin(); ii <= G->imax(); ii++)
			{
				Site st = G->template Of<Site>(ii);
				if(G->CheckGhost(st) != Grid::Inside) continue;
				for(int a = 0; a < T::nAxis; ++a)
				{
					FaceGetD(st, a, field);
					FluxGet(st, a, field, svec);
					Site lo = T::Adj(G, st, T::Dir(2*a));
					if(G->CheckGhost(lo) != Grid::Inside) { FaceGetD(lo, a, field); FluxGet(lo, a, field, svec); }
				}
			}
			//  Then the side sinks, from the faces just filled: a cell reads
			//  the face below it, which the cell below owns, and in the loop
			//  above it read it while another thread was writing it
			//  (ThreadSanitizer, a frozen arm with a viscosity law in 2-D)
			if(sink)
			{
#if defined(_OPENMP) || defined(OMP)
#pragma omp for
#endif
				for(int ii = G->imin(); ii <= G->imax(); ii++)
				{
					Site st = G->template Of<Site>(ii);
					if(G->CheckGhost(st) != Grid::Inside) continue;
					CellGet(st, field);
				}
			}
#if defined(_OPENMP) || defined(OMP)
		}
#endif
		if((int)_pos.size() < crsJ.RowSize()) _pos.assign(crsJ.RowSize(), -1);
#if defined(_OPENMP) || defined(OMP)
#pragma omp parallel firstprivate(svec)
		{
		//  the position of each column in the row being written (-1: not there)
		std::vector<int> pos(_pos);
#pragma omp for
#else
		std::vector<int> &pos = _pos;
#endif
		for(int ii = G->imin(); ii <= G->imax(); ii++)
		{
			Site st = G->template Of<Site>(ii);
			const int irow = T::Index(G, st);
			if( crsJ.IsBC(irow) ) continue;
			CellAcc cells;
			ColAcc cols;
			for(int d = 0; d < T::nDir; ++d)
			{
				const int n = d / 2;
				Site lo = (d % 2 == 0) ? T::Adj(G, st, T::Dir(d)) : st;
				const FaceC &fc = RowFace(lo, n, field);
				const FaceF &ff = RowFlux(lo, n, field, svec);
				if(ff.FG == 0 && ff.FT == 0) continue;
				//  the flux over its factor, times the derivative of the factor,
				//  with the sign the row takes the face with
				const double sg = (d % 2 == 0) ? -1.0 : 1.0;
				const double cG = (fc.fG != 0) ? sg * ff.FG / fc.fG : 0.0;
				const double cT = (fc.fT != 0) ? sg * ff.FT / fc.fT : 0.0;
				double aj[2];
				for(int j = 0; j < 2; ++j) aj[j] = cG * fc.dfG[j] + cT * fc.dfT[j];
				Site hi = Nb(lo, n, +1);
				const double sig = cap ? fc.sig : 0.0;
				const double dn = T::Spacing(G, n);
				//  H dG_n/dh: (p_hi - p_lo)/dn
				const double wn = aj[n] * fc.H / dn;
				cells.Add(hi, wn, sig);
				cells.Add(lo, -wn, sig);
				if(T::nAxis > 1)
				{
					//  H dG_t/dh: (p_A + p_B - p_C - p_D)/(4 d_t)
					const int t = 1 - n;
					const double wt = aj[t] * fc.H / (4.0 * T::Spacing(G, t));
					cells.Add(Nb(lo, t, +1), wt, sig);
					cells.Add(Nb(hi, t, +1), wt, sig);
					cells.Add(Nb(lo, t, -1), -wt, sig);
					cells.Add(Nb(hi, t, -1), -wt, sig);
				}
				//  G dH/dh, H the mean of the face's two cells
				for(int j = 0; j < 2; ++j)
				{
					if(fc.Gv[j] == 0) continue;
					cols.Add(T::Index(G, lo), aj[j] * 0.5 * fc.Gv[j]);
					cols.Add(T::Index(G, hi), aj[j] * 0.5 * fc.Gv[j]);
				}
			}
			//  the side sink: Mag(0) h^3/mu dS/dh_k, S of u = H G of the cell,
			//  G_a of the cell the mean of the normal G of its two faces
			if(_cf && _cfTerm && _cfTerm->Enabled() && _cfTerm->SideRate(st, field) != 0)
			{
				const double hoo = field.HH(st);
				const double base = (this->_NonDim->SpRef() / 3.0) * hoo*hoo*hoo / this->_NonDim->Viscosity(field.CC(st));
				const CellC &cc = RowCell(st, field);
				for(int a = 0; a < T::nAxis; ++a)
				{
					const double w = base * cc.sd[a] * cc.H * 0.5 / T::Spacing(G, a);
					Site lo = Nb(st, a, -1), hi = Nb(st, a, +1);
					const double sl = cap ? RowFace(lo, a, field).sig : 0.0;
					const double sh = cap ? RowFace(st, a, field).sig : 0.0;
					cells.Add(st, w, sl);
					cells.Add(lo, -w, sl);
					cells.Add(hi, w, sh);
					cells.Add(st, -w, sh);
				}
				for(int j = 0; j < 2; ++j) cols.Add(irow, base * cc.sd[j] * cc.Gv[j]);
			}
			//  each cell's weights over the stencil of its dp/dh
			for(int e = 0; e < cells.n; ++e)
			{
				const CellP &cp = RowPot(cells.s[e], field);
				if(cells.wL[e] != 0)
					for(int m = 0; m < cp.nw; ++m) cols.Add(cp.col[m], cells.wL[e] * cp.wL[m]);
				if(cells.wR[e] != 0 && cp.dR != 0) cols.Add(cp.col0, cells.wR[e] * cp.dR);
			}
			//  into the row: each column's position from one pass over the row
			//  (every column is there: SetMatrixA touched it)
			const int nz = crsJ.NonZero(irow);
			for(int k = 0; k < nz; ++k) pos[crsJ.Jcol(irow, k)] = k;
			for(int e = 0; e < cols.n; ++e)
			{
				const int k = pos[cols.c[e]];
				if(k >= 0 && crsJ.Jcol(irow, k) == cols.c[e]) crsJ.Element(irow, k) += cols.v[e];
				else
				{
#if defined(_OPENMP) || defined(OMP)
#pragma omp critical(rheology_insert)
#endif
					crsJ(irow, cols.c[e]) += cols.v[e];
				}
			}
			for(int k = 0; k < crsJ.NonZero(irow); ++k) pos[crsJ.Jcol(irow, k)] = -1;
		}
#if defined(_OPENMP) || defined(OMP)
		}
#endif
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

	//  The potential of a cell: p = sigma L - g1 + g2 (L the Laplacian of
	//  H + S, or its full curvature; g1 = Bo (H + S), g2 = Dp Pi(H); each
	//  with its term), and dp/dh = sigma sum_m wL[m] e_col[m] + dR e_col0
	struct CellP
	{
		double L = 0, g1 = 0, g2 = 0, dR = 0;
		int nw = 0, col0 = 0;
		int col[9];
		double wL[9];
	};
	//  A face: its state, factors and their derivatives by u, sigma
	struct FaceC
	{
		double H = 0, Tv[2] = {0, 0}, Gv[2] = {0, 0};
		double fG = 1, fT = 1, dfG[2] = {0, 0}, dfT[2] = {0, 0};
		double sig = 0;
		bool deriv = false;
	};
	//  The fluxes of the other terms through a face (the Jacobian's)
	struct FaceF { double FG = 0, FT = 0; };
	//  The last integrals of a face or a cell and the inputs they were of,
	//  bit for bit (Memo::Same): the integrals are a function of those
	//  alone, so the same inputs give them again (level: -1 none, 0 the
	//  values, 1 with the derivatives)
	struct Memo
	{
		enum { kIn = 7 };
		std::uint64_t key[kIn];
		double v[2] = {0, 0}, d[2][2] = {{0, 0}, {0, 0}}, h[2][3] = {{0, 0, 0}, {0, 0, 0}};
		int level = -1;
		static void Key(const double *in, int n, std::uint64_t *k) { std::memcpy(k, in, sizeof(double) * n); }
		bool Same(const double *in, int n, int need) const
		{
			if(level < need || MemoOff) return false;
			std::uint64_t k[kIn];
			Key(in, n, k);
			return std::memcmp(k, key, sizeof(std::uint64_t) * n) == 0;
		}
	};
	mutable std::vector<Memo> _fm[2], _cm;
public:
	//  Every integral worked out anew, the memo never consulted: for the
	//  unit test that the memo changes no bit (test_jacobian.cpp)
	static inline bool MemoOff = false;
private:
	//  A cell's side sink over Mag(0) h^3/mu, s, its derivatives by u, and
	//  the state it is of
	struct CellC
	{
		double H = 0, Tv[2] = {0, 0}, Gv[2] = {0, 0};
		double s = 1, sd[2] = {0, 0};
		bool deriv = false;
	};
	//  The weights a row puts on the dp/dh of each cell (sigma-weighted and
	//  plain), and its entries by column
	struct CellAcc
	{
		enum { kMax = 32 };
		int n = 0;
		int idx[kMax];
		Site s[kMax];
		double wL[kMax], wR[kMax];
		void Add(Site q, double w, double sig)
		{
			const int k = q.Index();
			for(int e = 0; e < n; ++e)
				if(idx[e] == k) { wL[e] += w*sig; wR[e] += w; return; }
			if(n == kMax) throw std::logic_error("RheologyKernel: the cells of a row overflow");
			idx[n] = k; s[n] = q; wL[n] = w*sig; wR[n] = w; ++n;
		}
	};
	struct ColAcc
	{
		enum { kMax = 64 };
		int n = 0;
		int c[kMax];
		double v[kMax];
		void Add(int col, double x)
		{
			for(int e = 0; e < n; ++e)
				if(c[e] == col) { v[e] += x; return; }
			if(n == kMax) throw std::logic_error("RheologyKernel: the columns of a row overflow");
			c[n] = col; v[n] = x; ++n;
		}
	};

	//  The caches, by the linear index of the site (that of the low cell for
	//  a face), each entry valid where its stamp is the generation of the
	//  state (_gen, new at each update; _jgen at each Jacobian for the
	//  fluxes of the other terms)
	mutable std::vector<CellP> _cp;
	mutable std::vector<unsigned> _cpGen;
	mutable std::vector<FaceC> _fc[2];
	mutable std::vector<unsigned> _fcGen[2];
	mutable std::vector<FaceF> _ff[2];
	mutable std::vector<unsigned> _ffGen[2];
	mutable std::vector<CellC> _cc;
	mutable std::vector<unsigned> _ccGen;
	mutable unsigned _gen = 0, _jgen = 0;
	//  The cells whose potential the faces of Update read
	mutable std::vector<Site> _potSites;
	//  The position of each column in the row being written (-1: not there)
	std::vector<int> _pos;

	void Size() const
	{
		Grid *G = this->_G;
		int n = 0;
		for(Site s = G->template First<Site>(); s != G->template Last<Site>(); ++s)
			n = std::max(n, T::Index(G, s) + 1);
		if((int)_table.side.size() == n) return;
		for(int a = 0; a < 2; ++a) { _table.fG[a].assign(n, 1.0); _table.fT[a].assign(n, 1.0); }
		_table.side.assign(n, 1.0);
		//  the caches, by linear index (0 and imax + 1 the sentinels)
		const size_t ns = (size_t)G->imax() + 2;
		_cp.assign(ns, CellP()); _cpGen.assign(ns, 0);
		for(int a = 0; a < 2; ++a)
		{
			_fc[a].assign(ns, FaceC()); _fcGen[a].assign(ns, 0); _fm[a].assign(ns, Memo());
			_ff[a].assign(ns, FaceF()); _ffGen[a].assign(ns, 0);
		}
		_cc.assign(ns, CellC()); _ccGen.assign(ns, 0); _cm.assign(ns, Memo());
		_keyValid = false;
		//  the cells the faces of Update read
		std::vector<char> mark(ns, 0);
		_potSites.clear();
		auto put = [&](Site q) { const int k = Slot(q); if(!mark[k]) { mark[k] = 1; _potSites.push_back(q); } };
		auto face = [&](Site lo, int a)
		{
			Site hi = Nb(lo, a, +1);
			put(lo); put(hi);
			if(T::nAxis > 1)
			{
				const int t = 1 - a;
				put(Nb(lo, t, +1)); put(Nb(hi, t, +1)); put(Nb(lo, t, -1)); put(Nb(hi, t, -1));
			}
		};
		for(int ii = G->imin(); ii <= G->imax(); ii++)
		{
			Site st = G->template Of<Site>(ii);
			if(G->CheckGhost(st) != Grid::Inside) continue;
			for(int a = 0; a < T::nAxis; ++a)
			{
				face(st, a);
				Site lo = T::Adj(G, st, T::Dir(2*a));
				if(G->CheckGhost(lo) != Grid::Inside) face(lo, a);
			}
		}
	}

	int Slot(Site q) const
	{
		const int k = q.Index();
		if(k < 0 || k >= (int)_cpGen.size()) throw std::logic_error("RheologyKernel: a site out of the grid");
		return k;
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

	//  The potential of cell k and its derivative by the film (CellP)
	void PotCompute(Site k, const Field &field) const
	{
		Grid *G = this->_G;
		const int slot = Slot(k);
		CellP &c = _cp[slot];
		c = CellP();
		const double hk = field.HH(k), sk = field.SS(k);
		c.col0 = T::Index(G, k);
		if(_cap && _fullK)
		{
			//  the full curvature of the 3 x 3 block about k
			double v[3][3], dK[3][3];
			auto sh = [this](Site q, int a, int sg) { return Nb(q, a, sg); };
			auto fv = [&field](Site q) { return field.HH(q) + field.SS(q); };
			curvature::Gather(k, (int)T::nAxis, sh, fv, v);
			const double dx = T::Spacing(G, 0), dy = (T::nAxis > 1) ? T::Spacing(G, 1) : dx;
			c.L = curvature::At(v, dx, dy, (int)T::nAxis, this->_NonDim->CurvE2(), dK);
			for(int i = 0; i < 3; ++i)
				for(int jj = 0; jj < 3; ++jj)
				{
					if(T::nAxis < 2 && jj != 1) continue;
					Site q = k;
					if(i != 1) q = Nb(q, 0, i - 1);
					if(jj != 1) q = Nb(q, 1, jj - 1);
					c.col[c.nw] = T::Index(G, q); c.wL[c.nw] = dK[i][jj]; ++c.nw;
				}
		}
		else if(_cap)
		{
			double lap = 0, cdiag = 0;
			c.col[0] = c.col0; c.nw = 1;
			for(int a = 0; a < T::nAxis; ++a)
			{
				const double dd = T::Spacing(G, a); const double r2 = 1.0 / (dd*dd);
				Site p1 = Nb(k, a, +1), m1 = Nb(k, a, -1);
				lap += ((field.HH(p1) + field.SS(p1)) - 2.0*(hk + sk) + (field.HH(m1) + field.SS(m1))) * r2;
				c.col[c.nw] = T::Index(G, p1); c.wL[c.nw] = r2; ++c.nw;
				c.col[c.nw] = T::Index(G, m1); c.wL[c.nw] = r2; ++c.nw;
				cdiag -= 2.0 * r2;
			}
			c.L = lap;
			c.wL[0] = cdiag;
		}
		if(_grav)
		{
			c.g1 = this->_NonDim->Bo() * (hk + sk);
			c.dR += -this->_NonDim->Bo();
		}
		if(_dis)
		{
			c.g2 = this->_NonDim->Dp() * Pi(hk);
			c.dR += this->_NonDim->Dp() * dPi(hk);
		}
		_cpGen[slot] = _gen;
	}
	const CellP &PotGet(Site k, const Field &field) const
	{
		const int slot = Slot(k);
		if(_cpGen[slot] != _gen) PotCompute(k, field);
		return _cp[slot];
	}
	//  p = sigma lap(H+S) - Bo (H+S) + Dp Pi(H), sigma that of the face
	double PotValue(const CellP &c, double sig) const
	{
		double p = 0;
		if(_cap) p += sig * c.L;
		if(_grav) p -= c.g1;
		if(_dis) p += c.g2;
		return p;
	}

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
	//  n, its factors and their derivatives by u = H G
	const FaceC &FaceCompute(Site lo, int n, const Field &field, bool deriv) const
	{
		Grid *G = this->_G;
		const tEdge te = T::Dir(2*n + 1);
		Site hi = Nb(lo, n, +1);
		const double dn = T::Spacing(G, n);
		const double hl = field.HH(lo), hh = field.HH(hi);
		const double cc = 0.5*(field.CC(lo) + field.CC(hi));
		const double sig = _cap ? this->_NonDim->SurfaceTension(cc) : 0.0;
		const double asma = _mar ? this->_NonDim->As() * this->_NonDim->Ma() : 0.0;
		const int slot = Slot(lo);
		FaceC &fs = _fc[n][slot];
		fs = FaceC();
		fs.sig = sig;
		fs.H = 0.5*(hl + hh);
		//  normal: component n
		const double Gn = (PotValue(PotGet(hi, field), sig) - PotValue(PotGet(lo, field), sig)) / dn;
		const double Tn = asma * (field.CC(hi) - field.CC(lo)) / dn;
		double Gt = 0, Tt = 0;
		const int t = 1 - n;
		if(T::nAxis > 1)
		{
			const double wT = 1.0 / (4.0 * T::Spacing(G, t));
			Site A = Nb(lo, t, +1), B = Nb(hi, t, +1), C = Nb(lo, t, -1), D = Nb(hi, t, -1);
			Gt = ((PotValue(PotGet(A, field), sig) + PotValue(PotGet(B, field), sig))
			    - (PotValue(PotGet(C, field), sig) + PotValue(PotGet(D, field), sig))) * wT;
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
		Factors(fs, this->_NonDim->Viscosity(cc), deriv, _fm[n][slot]);
		_fcGen[n][slot] = _gen;
		return fs;
	}
	const FaceC &FaceGet(Site lo, int n, const Field &field) const
	{
		const int slot = Slot(lo);
		if(_fcGen[n][slot] != _gen) return FaceCompute(lo, n, field, false);
		return _fc[n][slot];
	}
	//  the same with the derivatives of the factors
	const FaceC &FaceGetD(Site lo, int n, const Field &field) const
	{
		const int slot = Slot(lo);
		if(_fcGen[n][slot] != _gen || !_fc[n][slot].deriv) return FaceCompute(lo, n, field, true);
		return _fc[n][slot];
	}
	//  The caches as the rows of the Jacobian read them: filled beforehand,
	//  so a miss (none is expected) is filled one thread at a time
	const FaceC &RowFace(Site lo, int n, const Field &field) const
	{
		const int slot = Slot(lo);
		if(_fcGen[n][slot] == _gen && _fc[n][slot].deriv) return _fc[n][slot];
		const FaceC *r = nullptr;
#if defined(_OPENMP) || defined(OMP)
#pragma omp critical(rheology_cache)
#endif
		r = &FaceGetD(lo, n, field);
		return *r;
	}
	const FaceF &RowFlux(Site lo, int n, const Field &field, std::vector<Site> &svec) const
	{
		const int slot = Slot(lo);
		if(_ffGen[n][slot] == _jgen) return _ff[n][slot];
		const FaceF *r = nullptr;
#if defined(_OPENMP) || defined(OMP)
#pragma omp critical(rheology_cache)
#endif
		r = &FluxGet(lo, n, field, svec);
		return *r;
	}
	const CellC &RowCell(Site st, const Field &field) const
	{
		const int slot = Slot(st);
		if(_ccGen[slot] == _gen && _cc[slot].deriv) return _cc[slot];
		const CellC *r = nullptr;
#if defined(_OPENMP) || defined(OMP)
#pragma omp critical(rheology_cache)
#endif
		r = &CellGet(st, field);
		return *r;
	}
	const CellP &RowPot(Site k, const Field &field) const
	{
		const int slot = Slot(k);
		if(_cpGen[slot] == _gen) return _cp[slot];
		const CellP *r = nullptr;
#if defined(_OPENMP) || defined(OMP)
#pragma omp critical(rheology_cache)
#endif
		r = &PotGet(k, field);
		return *r;
	}
	//  The other terms' fluxes through the face, from the cell inside (as
	//  FaceVolumeFluxes forms them)
	const FaceF &FluxGet(Site lo, int n, const Field &field, std::vector<Site> &svec) const
	{
		Grid *G = this->_G;
		const int slot = Slot(lo);
		FaceF &ff = _ff[n][slot];
		if(_ffGen[n][slot] == _jgen) return ff;
		Site s = lo;
		int d = 2*n + 1;
		if(G->CheckGhost(lo) != Grid::Inside) { s = Nb(lo, n, +1); d = 2*n; }
		G->SetSite(svec, s);
		ff = FaceF();
		for(size_t k = 0; k < _gTerms.size(); ++k)
			if(_gTerms[k]->Enabled()) ff.FG += _gTerms[k]->FaceFlux(s, d, field, svec);
		if(_tTerm && _tTerm->Enabled()) ff.FT = _tTerm->FaceFlux(s, d, field, svec);
		_ffGen[n][slot] = _jgen;
		return ff;
	}

	//  f_G and f_T of the face and their derivatives by u (the values those
	//  of the plain quadrature to the bit either way: Rheology::Integrals1)
	void Factors(FaceC &fs, double mu0hat, bool deriv, Memo &mo) const
	{
		const Rheology &rh = this->_NonDim->Rheo();
		const double Tv[2] = {fs.Tv[0], fs.Tv[1]}, u[2] = {fs.H*fs.Gv[0], fs.H*fs.Gv[1]};
		const double in[5] = {Tv[0], Tv[1], u[0], u[1], mu0hat};
		const int need = deriv ? 1 : 0;
		if(!mo.Same(in, 5, need))
		{
			if(!deriv) rh.Integrals(Tv, u, 2, mu0hat, mo.v[0], mo.v[1]);
			else rh.Integrals1(Tv, u, 2, mu0hat, mo.v, mo.d);
			Memo::Key(in, 5, mo.key);
			mo.level = need;
		}
		fs.fG = 3.0*mo.v[1]; fs.fT = 2.0*mo.v[0];
		if(!deriv) return;
		fs.deriv = true;
		for(int j = 0; j < 2; ++j) { fs.dfG[j] = 3.0*mo.d[1][j]; fs.dfT[j] = 2.0*mo.d[0][j]; }
	}

	//  The side sink of a cell from its faces: G_a and T_a the means of
	//  the normal components of its two faces along a (the body force
	//  across the strip in 1-D), H its own; with deriv, its derivatives by u
	const CellC &CellCompute(Site st, const Field &field, bool deriv) const
	{
		const int slot = Slot(st);
		CellC &c = _cc[slot];
		c = CellC();
		c.H = field.HH(st);
		for(int a = 0; a < T::nAxis; ++a)
			for(int side = 0; side < 2; ++side)
			{
				Site lo = side ? st : Nb(st, a, -1);
				const FaceC &f = FaceGet(lo, a, field);
				c.Gv[a] += 0.5 * f.Gv[a];
				c.Tv[a] += 0.5 * f.Tv[a];
			}
		if(T::nAxis == 1)
		{
			double x, y, b[2];
			T::SiteXY(this->_G, st, x, y);
			Body(x, 0.0, b);
			c.Gv[1] = b[1];
		}
		const double mu = this->_NonDim->Viscosity(field.CC(st));
		const double u[2] = {c.H*c.Gv[0], c.H*c.Gv[1]};
		Side(c.Tv, u, mu, c.s, deriv ? c.sd : nullptr, _cm[slot]);
		c.deriv = deriv;
		_ccGen[slot] = _gen;
		return c;
	}
	const CellC &CellGet(Site st, const Field &field) const
	{
		const int slot = Slot(st);
		if(_ccGen[slot] != _gen || !_cc[slot].deriv) return CellCompute(st, field, true);
		return _cc[slot];
	}


	//  The side sink of a cell over Mag(0) h^3/mu, as a function of u
	//  (S the number type: double, or a dual for its derivative)
	//  The side sink of a cell over Mag(0) h^3/mu as a function of u = H G
	//  (T fixed), and (sd given) its derivatives by u: from the integrals
	//  and their first derivatives (Rheology::Integrals1), with the second
	//  for sd (Integrals2, the same values to the bit, so s is the same
	//  either way).
	//    1-D strip: d(q_y)/dy = (dq_y/dG) . dG/dy, dG/dy = SpRef (f1, f2):
	//      3 [u_y (dI2/du . (f1, f2)) + I2 f2] (T_y = 0);
	//    frozen arm: q_r/r0 + (dq/dG) . dG/dr:
	//      3 I2 f2 + 3 [T_r (dI1/du . d) + u_r (dI2/du . d) + I2 d_r],
	//      d = f2 e_r - f1 e_theta.
	void Side(const double Tv[2], const double u[2], double mu0hat, double &s, double *sd, Memo &mo) const
	{
		const Rheology &rh = this->_NonDim->Rheo();
		const double f2 = this->_NonDim->SpinF2(), f1 = this->_NonDim->SpinF1();
		const double in[5] = {Tv[0], Tv[1], u[0], u[1], mu0hat};
		const int need = sd ? 1 : 0;
		if(!mo.Same(in, 5, need))
		{
			if(sd) rh.Integrals2(Tv, u, 2, mu0hat, mo.v, mo.d, mo.h);
			else rh.Integrals1(Tv, u, 2, mu0hat, mo.v, mo.d);
			Memo::Key(in, 5, mo.key);
			mo.level = need;
		}
		const double (&I)[2] = mo.v;
		const double (&dI)[2][2] = mo.d;
		const double (&hI)[2][3] = mo.h;
		//  d2I_k/du_i du_j
		auto H = [&](int k, int i, int j) { return hI[k][i + j]; };
		if(!_frozen)
		{
			const double gg = dI[1][0]*f1 + dI[1][1]*f2;
			s = 3.0 * (u[1] * gg + I[1] * f2);
			if(sd)
				for(int j = 0; j < 2; ++j)
					sd[j] = 3.0 * ((j == 1 ? gg : 0.0) + u[1] * (H(1, 0, j)*f1 + H(1, 1, j)*f2) + dI[1][j] * f2);
			return;
		}
		const double r0 = std::sqrt(_arm[0]*_arm[0] + _arm[1]*_arm[1]);
		const double er[2] = {r0 > 0 ? _arm[0]/r0 : 1.0, r0 > 0 ? _arm[1]/r0 : 0.0};
		const double et[2] = {-er[1], er[0]};
		const double dv[2] = {f2*er[0] - f1*et[0], f2*er[1] - f1*et[1]};
		const double Tr = Tv[0]*er[0] + Tv[1]*er[1];
		const double ur = u[0]*er[0] + u[1]*er[1];
		const double dr = dv[0]*er[0] + dv[1]*er[1];
		const double g1 = dI[0][0]*dv[0] + dI[0][1]*dv[1];
		const double g2 = dI[1][0]*dv[0] + dI[1][1]*dv[1];
		s = (3.0*f2) * I[1] + 3.0 * ((Tr*g1 + ur*g2) + I[1]*dr);
		if(sd)
			for(int j = 0; j < 2; ++j)
			{
				const double g1j = H(0, 0, j)*dv[0] + H(0, 1, j)*dv[1];
				const double g2j = H(1, 0, j)*dv[0] + H(1, 1, j)*dv[1];
				sd[j] = (3.0*f2) * dI[1][j] + 3.0 * ((Tr*g1j + er[j]*g2 + ur*g2j) + dI[1][j]*dr);
			}
	}
};

#ifdef _DEF_YUZEN_
}	// END: namespace yuzen
#endif

#endif //_RHEOLOGY_KERNEL_INCLUDED_
