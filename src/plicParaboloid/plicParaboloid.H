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

Class
    Foam::plicParaboloid

Description
    PLIC polygon-integral paraboloid curvature estimation for OpenCFD OpenFOAM v2606.
    Reconstructs PLIC polygons from volume fractions and supplied normals,
    or accepts existing polygons. Exchanges point-neighbour stencil data
    across processor boundaries and retains a supplied fallback on failure.

SourceFiles
    plicParaboloid.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_plicParaboloid_H
#define Foam_plicParaboloid_H

#include "fvMesh.H"
#include "volFields.H"
#include "pointField.H"
#include "dictionary.H"
#include "plicParaboloidFit.H"
#include "reconstructionSchemes.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class plicParaboloid Declaration
\*---------------------------------------------------------------------------*/

class plicParaboloid
{
    // Private Data

        //- Mesh on which reconstruction and fitting are performed
        const fvMesh& mesh_;

        //- Numerical tolerances and rejection controls for the fitting kernel
        plicParaboloidFit::Options options_;

        //- Computed curvature, with fallback values where fitting fails
        volScalarField K_;

        //- Per-cell fit status stored as a scalar for output and visualization
        volScalarField status_;

        //- Number of accepted cell rows in each fit
        volScalarField samples_;

        //- Condition number of the scaled least-squares system
        volScalarField condition_;

        //- Maximum height residual for each fit
        volScalarField heightResidual_;

        //- Retain complete per-cell fits only when polygon output is requested
        bool storeFitData_;
        List<plicParaboloidFit::Result> fitData_;


    // Private Member Functions

        //- Check dimensionality and supported coupled boundary patches
        void checkMesh() const;

  public:

    // Constructors

        //- Construct from mesh and numerical controls
        explicit plicParaboloid
        (
            const fvMesh&,
            const dictionary&
        );

        //- No copy construct
        plicParaboloid(const plicParaboloid&) = delete;

        //- No copy assignment
        void operator=(const plicParaboloid&) = delete;


    // Member Functions

        //- Compute curvature directly from per-cell PLIC polygons and normals
        void correctFromPolygons
        (
            const UList<plicParaboloidFit::InterfacePolygons>&,
            const volScalarField& fallback
        );

        //- Compute curvature from an existing geometric-VoF reconstruction.
        //  Reuse its polygons and outward normals, retaining fallback
        //  curvature wherever polygon extraction or fitting fails.
        void correctFromReconstruction
        (
            reconstructionSchemes& reconstruction,
            const volScalarField& fallback
        );

        //- Compute curvature from an already extracted reconstruction surface
        void correctFromReconstruction
        (
            reconstructionSchemes& reconstruction,
            const reconstructionSchemes::interface& surface,
            const volScalarField& fallback
        );

        //- Return the curvature field, with fallback where fitting failed
        const volScalarField& K() const
        {
            return K_;
        }

        //- Return the per-cell reconstruction or fit status
        const volScalarField& status() const
        {
            return status_;
        }

        //- Return the number of accepted cell rows in each fit
        const volScalarField& samples() const
        {
            return samples_;
        }

        //- Return the condition estimate of the scaled QR factor
        const volScalarField& condition() const
        {
            return condition_;
        }

        //- Return the maximum volume residual divided by projected area
        const volScalarField& heightResidual() const
        {
            return heightResidual_;
        }

        //- Write reconstructed polygons and their corresponding fit data
        void writePlicPolygons
        (
            const reconstructionSchemes::interface& surface
        ) const;

        //- Write curvature and diagnostic fields
        void write() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif


// ************************************************************************* //
