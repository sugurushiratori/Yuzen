/**************************************************************************
*  Yuzen - thin liquid film flow solver (lubrication approximation)
*
*  CoriolisParallelKernel.h : the flux of the in-plane gravity that the
*                             Coriolis force turns across it (2-D)
*
*  With the Coriolis factors the in-plane gravity g moves the film by
*  h^3/(3 mu) [Re phi g + sign(w) Im phi e_z x g] (CoriolisBodyKernel.h,
*  where the same is done for the forces of the rotating frame).
*  ParallelGravityKernel carries the first part; this one the second, the
*  same skeleton with the coefficient s (e_z x Pg)/3, s = -sign(w), along
*  each axis and the mobility s DPerp >= 0. In 1-D e_z x g is across the
*  strip and uniform, and moves nothing: the term is off there.
*
*  Copyright 2017-2026 Suguru Shiratori, Tokyo City University
*  SPDX-License-Identifier: Apache-2.0
**************************************************************************/

#ifndef _CORIOLIS_PARALLEL_KERNEL_INCLUDED_
#define _CORIOLIS_PARALLEL_KERNEL_INCLUDED_

#include "ParallelGravityKernel.h"
#include "MyMath.h"

#ifdef _DEF_YUZEN_
namespace yuzen{
#endif

template<class T>
class CoriolisParallelKernel : public ParallelGravityKernel<T>
{
public:
	typedef typename T::Grid      Grid;
	typedef typename T::Site      Site;
	typedef typename T::Field     Field;
	typedef typename T::Boundary  Boundary;
	typedef PhysicsFace::tEdge    tEdge;

	CoriolisParallelKernel() : ParallelGravityKernel<T>() {}
	virtual ~CoriolisParallelKernel(){}

	virtual void Build(Input::I_Physics &inp_phys, Grid *g, NonDimensionalNumbers *nonDim, Boundary *bc)
	{
		ParallelGravityKernel<T>::Build(inp_phys, g, nonDim, bc);
		_pg[0] = nonDim->Pgx();
		_pg[1] = (T::nAxis > 1) ? nonDim->Pgy() : 0.0;
		this->_enabled = inp_phys.HorizontalGravity.Enable && inp_phys.Centrifugal.Enable
		              && inp_phys.Centrifugal.Coriolis && T::nAxis == 2;
	}

protected:
	double _pg[2] = {0, 0};

	double S() const { return -this->_NonDim->Mob().CoriolisSign(); }
	//  s (e_z x Pg) along axis a
	double P(int a) const { return S() * ((a == 0) ? -_pg[1] : _pg[0]); }

	virtual double Drive(Site &s, tEdge te) const
	{
		(void)s;
		const int d = T::DirIndex(te);
		return d < 0 ? 0.0 : Math::Sign(P(d/2));
	}
	virtual double DriveFace(Site &s, tEdge te) const { return Drive(s, te); }
	virtual double Mag(int axis) const { return P(axis) / 3.0; }

	virtual bool   MobGeneral() const      { return true; }
	virtual double MobUp(double hf) const  { return S() * this->_NonDim->Mob().DPerpPerH(hf); }
	virtual double MobdUp(double hf) const { return S() * this->_NonDim->Mob().dDPerpPerH(hf); }
	virtual double MobdD(double hf) const  { return S() * this->_NonDim->Mob().dDPerp(hf); }

	/** @brief Added to the in-plane gravity's velocity, written first. */
	virtual bool AddVelocity() const { return true; }

private:
	CoriolisParallelKernel(const CoriolisParallelKernel&);
	void operator=(const CoriolisParallelKernel&);
};

#ifdef _DEF_YUZEN_
}	// END: namespace yuzen
#endif

#endif //_CORIOLIS_PARALLEL_KERNEL_INCLUDED_
