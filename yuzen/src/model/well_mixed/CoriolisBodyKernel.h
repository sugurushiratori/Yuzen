/**************************************************************************
*  Yuzen - thin liquid film flow solver (lubrication approximation)
*
*  CoriolisBodyKernel.h : the flux of the forces of the rotating frame
*                         that the Coriolis force turns across them
*
*  With the Coriolis force (Physics.Centrifugal.Coriolis) the flux of the
*  centrifugal and Euler forces G of the rotating frame is
*
*      q = (Sp_ref/3)/mu [ h^3 Re phi G + sign(w) h^3 Im phi e_z x G ],
*
*  phi the Ekman factor of h/delta (CoriolisProfile.h). CentrifugalKernel
*  carries the first part, with the mobility D(h) = h^3 Re phi of
*  Mobility.h; this term carries the second, the same skeleton with the
*  drive e_z x G and the mobility DPerp(h) = sign(w) h^3 Im phi.
*
*  Upwinding needs a mobility of one sign. Im phi < 0, so the mobility here
*  is s DPerp >= 0 with s = -sign(w), and the drive s (e_z x G): the
*  product is the flux above.
*
*  In 1-D (the strip r_y = 0) the drive along x is the x part of e_z x G,
*  -G_y = f1 r_x, the Euler force turned outwards (nothing without a rate
*  schedule), and the y part of the divergence, d/dy of sign(w) h^3 Im phi
*  G_x, is the side outflow f1 DPerp (the sink factor is 2 with a frozen
*  arm, as for the centrifugal force). In 2-D the perpendicular part of the
*  centrifugal force itself enters as well.
*
*  Copyright 2017-2026 Suguru Shiratori, Tokyo City University
*  SPDX-License-Identifier: Apache-2.0
**************************************************************************/

#ifndef _CORIOLIS_BODY_KERNEL_INCLUDED_
#define _CORIOLIS_BODY_KERNEL_INCLUDED_

#include "CentrifugalKernel.h"

#ifdef _DEF_YUZEN_
namespace yuzen{
#endif

template<class T>
class CoriolisBodyKernel : public CentrifugalKernel<T>
{
public:
	typedef typename T::Grid      Grid;
	typedef typename T::Site      Site;
	typedef typename T::Field     Field;
	typedef typename T::Boundary  Boundary;
	typedef typename T::VelField  VelField;
	typedef PhysicsFace::tEdge    tEdge;

	CoriolisBodyKernel() : CentrifugalKernel<T>() {}
	virtual ~CoriolisBodyKernel(){}

	/**
	 * @brief Build as the centrifugal force, and switch on only where
	 *        e_z x G has a part this grid carries: with the Coriolis
	 *        force, and a rate schedule in 1-D (the Euler force).
	 */
	virtual void Build(Input::I_Physics &inp_phys, Grid *g, NonDimensionalNumbers *nonDim, Boundary *bc)
	{
		CentrifugalKernel<T>::Build(inp_phys, g, nonDim, bc);
		this->_enabled = inp_phys.Centrifugal.Enable && inp_phys.Centrifugal.Coriolis
		              && (this->_sched || T::nAxis == 2);
	}

protected:
	//  s = -sign(w): makes the mobility s DPerp >= 0
	double S() const { return -this->_NonDim->Mob().CoriolisSign(); }

	/** @brief s (e_z x G) along axis a, G = f2 r + f1 (r_y, -r_x). */
	double Perp(int a, double along, Site &s, tEdge te) const
	{
		double rx, ry;
		this->ArmAt(a, along, s, te, rx, ry);
		const double f2 = this->_sched ? this->_NonDim->SpinF2() : 1.0;
		const double f1 = this->_sched ? this->_NonDim->SpinF1() : 0.0;
		const double gx = f2*rx + f1*ry, gy = f2*ry - f1*rx;
		return S() * ((a == 0) ? -gy : gx);
	}

	virtual double Drive(Site &s, tEdge te) const
	{
		const int d = T::DirIndex(te);
		if(d < 0) return 0.0;
		return Perp(d/2, this->_frozen ? 0.0 : T::CellAvgCoord(this->_G, s, te), s, te);
	}
	virtual double DriveFace(Site &s, tEdge te) const
	{
		const int d = T::DirIndex(te);
		if(d < 0) return 0.0;
		return Perp(d/2, this->_frozen ? 0.0 : T::FaceCoord(this->_G, s, te), s, te);
	}

	//  The face mobility s DPerp (over h for the upwinded form)
	virtual bool   MobGeneral() const      { return true; }
	virtual double MobUp(double hf) const  { return S() * this->_NonDim->Mob().DPerpPerH(hf); }
	virtual double MobdUp(double hf) const { return S() * this->_NonDim->Mob().dDPerpPerH(hf); }
	virtual double MobdD(double hf) const  { return S() * this->_NonDim->Mob().dDPerp(hf); }

	//  The side outflow: d/dy of the y part, f1 DPerp (2 f1 DPerp with a frozen arm)
	virtual bool   SideGeneral() const       { return true; }
	virtual double SideD(double h) const     { return this->_NonDim->Mob().DPerp(h); }
	virtual double SideDperH(double h) const { return this->_NonDim->Mob().DPerpPerH(h); }
	virtual double SidedD(double h) const    { return this->_NonDim->Mob().dDPerp(h); }
	virtual double SideFactor() const
	{ return (this->_frozen ? 2.0 : 1.0) * (this->_sched ? this->_NonDim->SpinF1() : 0.0); }

	//  (the Coriolis factors and a generalized Newtonian viscosity are not combined)
	virtual double SideCoef(Site &s) const { (void)s; return this->SideMag(); }
	/** @brief Added to the centrifugal velocity, which CentrifugalKernel wrote first. */
	virtual bool AddVelocity() const { return true; }

private:
	CoriolisBodyKernel(const CoriolisBodyKernel&);
	void operator=(const CoriolisBodyKernel&);
};

#ifdef _DEF_YUZEN_
}	// END: namespace yuzen
#endif

#endif //_CORIOLIS_BODY_KERNEL_INCLUDED_
