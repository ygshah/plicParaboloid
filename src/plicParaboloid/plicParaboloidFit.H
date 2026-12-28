/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Yash Girish Shah
-------------------------------------------------------------------------------
License
    This file is part of plicParaboloid, an extension for OpenFOAM.

    plicParaboloid is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    plicParaboloid is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License

    for more details.

    You should have received a copy of the GNU General Public License
    along with plicParaboloid. If not, see <http://www.gnu.org/licenses/>.

    SPDX-License-Identifier: GPL-3.0-or-later

Namespace
    Foam::plicParaboloidFit

Description
    OpenFOAM-native polygon-integral paraboloid fitting and curvature
    evaluation after Jibben, Carlson and Francois (2019).

    Reference:
    \verbatim
        Z. Jibben, N. N. Carlson and M. M. Francois,
        A paraboloid fitting technique for calculating curvature from
        piecewise-linear interface reconstructions on 3D unstructured meshes,
        Computers & Mathematics with Applications, 78 (2019), 643-653.
        doi:10.1016/j.camwa.2018.09.009
    \endverbatim

\*---------------------------------------------------------------------------*/

#ifndef Foam_plicParaboloidFit_H
#define Foam_plicParaboloidFit_H

#include "FixedList.H"
#include "IndirectList.H"
#include "List.H"
#include "UList.H"
#include "pointField.H"
#include "scalar.H"
#include "vector.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace plicParaboloidFit
{

// * * * * * * * * * * * * * * * Vector Functions * * * * * * * * * * * * //

//- Return true if every vector component is finite
bool finite(const vector&);

//- Normalize a finite, non-zero vector and return true on success
bool unit(const vector&, vector&);

// * * * * * * * * * * * * * * * Fitting Data Types * * * * * * * * * * * //

//- PLIC polygon pieces and outward normal associated with one mesh cell.
//  All polygons must be coplanar and have disjoint interiors. Their moments
//  are summed before constructing the cell's least-squares row.
struct InterfacePolygons
{
    //- Ordered vertices for each disjoint polygon
    List<pointField> polygons;

    //- Interface normal directed from phase 1 to phase 0; any polygon winding
    vector normal = vector::zero;
};

//- Read per-cell interface polygons and normal from an OpenFOAM stream
Istream& operator>>(Istream&, InterfacePolygons&);

//- Write per-cell interface polygons and normal to an OpenFOAM stream
Ostream& operator<<(Ostream&, const InterfacePolygons&);

//- Test two per-cell interface representations for equality
bool operator==(const InterfacePolygons&, const InterfacePolygons&);

//- Test two per-cell interface representations for inequality
bool operator!=(const InterfacePolygons&, const InterfacePolygons&);

//- Numerical tolerances and stencil rejection controls
struct Options
{
    //- Minimum dot product of neighbour and target unit normals
    scalar minNormalDot = 0.05;

    //- Minimum projected area divided by lengthScale squared
    scalar minArea = 1e-14;

    //- Maximum plane distance divided by lengthScale
    scalar planeTolerance = 1e-8;

    //- Rank threshold for the scaled QR decomposition
    scalar rankTolerance = 1e-12;

    //- Maximum infinity-norm condition of the equilibrated R factor
    scalar maxCondition = 1e10;

    //- Reject the entire stencil when an oblique neighbour is present
    bool rejectObliqueStencil = true;
};

//- Fit completion and failure states
enum Status
{
    success = 0,
    invalidTarget = 1,
    tooFewCells = 2,
    badGeometry = 3,
    obliqueStencil = 4,
    rankDeficient = 5,
    illConditioned = 6,
    nonFinite = 7
};

//- Paraboloid fit result and associated diagnostics
struct Result
{
    //- Completion state
    Status status = invalidTarget;

    //- Numbers of accepted and rejected stencil cells
    label usedCells = 0, rejectedCells = 0;

    //- Curvature and numerical diagnostics
    scalar curvature = 0, condition = 0, rmsVolumeResidual = 0,
           maxHeightResidual = 0, area = 0;

    //- Coefficients of z/L = c0 + c1*x/L + c2*y/L + ...
    FixedList<scalar, 6> coefficients{ { 0, 0, 0, 0, 0, 0 } };

    //- Origin of the target-cell local coordinate frame
    point origin = point::zero;

    //- First tangent direction of the local coordinate frame
    vector e1 = vector::zero;

    //- Second tangent direction of the local coordinate frame
    vector e2 = vector::zero;

    //- Target-cell outward unit normal
    vector normal = vector::zero;

    //- Length used to normalize local coordinates
    scalar lengthScale = 0;
};

// * * * * * * * * * * * * * * * Member Functions * * * * * * * * * * * //

//- Return a stable textual name for a fit status
const char* statusName(Status s);

//- Construct an orthonormal tangent frame for a unit normal
void frame(const vector& n, vector& e1, vector& e2);

//- Calculate the area centroid and total projected area of polygon pieces
bool centroid(const InterfacePolygons&, point&, scalar&);

//- Calculate the six normalized planar moments of an ordered polygon
bool moments
(
    const pointField&,
    const point&,
    const vector&,
    const vector&,
    scalar,
    FixedList<scalar, 6>&
);

//- Fit a paraboloid to a contiguous stencil of per-cell interfaces
Result fit
(
    const UList<InterfacePolygons>&,
    label target = 0,
    scalar lengthScale = 0,
    const Options& = Options()
);

//- Fit a paraboloid to an indirectly addressed stencil without copying it
Result fit
(
    const UIndirectList<InterfacePolygons>&,
    label target = 0,
    scalar lengthScale = 0,
    const Options& = Options()
);

} // End namespace plicParaboloidFit
} // End namespace Foam

#endif

// ************************************************************************* //
