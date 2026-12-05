/**************************************************************************
*  Yuzen - thin liquid film flow solver (lubrication approximation)
*
*  RheoFaceTable.h : the factors of a generalized Newtonian viscosity on
*                    the mobilities of each face (Rheology.h), as the
*                    physics terms look them up
*
*  RheologyKernel fills the table from the film (each time the coefficients
*  are formed); the terms divide the viscosity of a face by its factor:
*  f_G for the terms driven by a forcing (capillary pressure, gravities,
*  disjoining pressure, centrifugal force), f_T for the Marangoni flux, and
*  the centrifugal term takes the side sink of a cell from side[]. Without
*  [Fluid.Rheology] there is no table, and nothing is divided.
*
*  Copyright 2017-2026 Suguru Shiratori, Tokyo City University
*  SPDX-License-Identifier: Apache-2.0
**************************************************************************/

#ifndef _RHEO_FACE_TABLE_INCLUDED_
#define _RHEO_FACE_TABLE_INCLUDED_

#include <vector>
#include "PhysicsFace.h"

#ifdef _DEF_YUZEN_
namespace yuzen{
#endif

template<class T>
struct RheoFaceTable
{
	typedef typename T::Grid Grid;
	typedef typename T::Site Site;

	bool on = false;
	//  The factors of the face between row i and its neighbor on the high
	//  side along axis a: fG[a][i], fT[a][i] (1 where not formed)
	std::vector<double> fG[2], fT[2];
	//  The side sink of each cell over the Newtonian one's coefficient
	//  (Mag(0) side[i] D(h)/mu takes the place of SideMag D(h)/mu)
	std::vector<double> side;

	/** @brief The row and axis of face te of s, as stored. */
	void Locate(Grid *g, Site s, PhysicsFace::tEdge te, int &row, int &axis) const
	{
		const int d = T::DirIndex(te);
		axis = d / 2;
		row = (d % 2 == 1) ? T::Index(g, s) : T::Index(g, T::Adj(g, s, te));
	}
	double FaceG(Grid *g, Site s, PhysicsFace::tEdge te) const
	{
		int row, a; Locate(g, s, te, row, a);
		return (row >= 0 && row < (int)fG[a].size()) ? fG[a][row] : 1.0;
	}
	double FaceT(Grid *g, Site s, PhysicsFace::tEdge te) const
	{
		int row, a; Locate(g, s, te, row, a);
		return (row >= 0 && row < (int)fT[a].size()) ? fT[a][row] : 1.0;
	}
	double Side(Grid *g, Site s) const
	{
		const int row = T::Index(g, s);
		return (row >= 0 && row < (int)side.size()) ? side[row] : 1.0;
	}
};

#ifdef _DEF_YUZEN_
}	// END: namespace yuzen
#endif

#endif //_RHEO_FACE_TABLE_INCLUDED_
