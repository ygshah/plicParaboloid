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

Description
    PLIC stencil assembly and curvature-field evaluation

    for Foam::plicParaboloid.

\*---------------------------------------------------------------------------*/

#include "plicParaboloid.H"
#include "reconstructionSchemes.H"
#include "CPCCellToCellStencil.H"
#include "extendedCentredCellToCellStencil.H"
#include "DynamicList.H"
#include "processorPolyPatch.H"
#include "zeroGradientFvPatchFields.H"
#include "Switch.H"
#include "Time.H"
#include "globalIndex.H"
#include "OFstream.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
// * * * * * * * * * * * * * * * Constructors * * * * * * * * * * * * * * //

plicParaboloid::plicParaboloid
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    mesh_(mesh),
    K_
    (
        IOobject
        (
            "plicParaboloidK",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless / dimLength, 0),
        zeroGradientFvPatchScalarField::typeName
    ),
    status_
    (
        IOobject
        (
            "plicParaboloidStatus",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("inactive", dimless, -1),
        zeroGradientFvPatchScalarField::typeName
    ),
    samples_
    (
        IOobject
        (
            "plicParaboloidSamples",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0),
        zeroGradientFvPatchScalarField::typeName
    ),
    condition_
    (
        IOobject
        (
            "plicParaboloidCondition",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0),
        zeroGradientFvPatchScalarField::typeName
    ),
    heightResidual_
    (
        IOobject
        (
            "plicParaboloidHeightResidual",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimLength, 0),
        zeroGradientFvPatchScalarField::typeName
    ),
    storeFitData_(dict.getOrDefault<bool>("writePlicPolygons", false)),
    fitData_(storeFitData_ ? mesh.nCells() : 0)
{
    options_.minNormalDot = dict.getOrDefault<scalar>("minNormalDot", 0.05);
    options_.minArea = dict.getOrDefault<scalar>("minScaledArea", 1e-14);
    options_.planeTolerance = dict.getOrDefault<scalar>("planeTolerance", 1e-8);
    options_.rankTolerance = dict.getOrDefault<scalar>("rankTolerance", 1e-12);
    options_.maxCondition = dict.getOrDefault<scalar>("maxCondition", 1e10);
    options_.rejectObliqueStencil =
        dict.getOrDefault<Switch>("rejectObliqueStencil", true);

    if
    (
        !(options_.minNormalDot >= 0 && options_.minNormalDot < 1)
     || !
        (
            options_.minArea > 0
         && options_.planeTolerance > 0
         && options_.rankTolerance > 0
         && options_.rankTolerance < 1
         && options_.maxCondition > 1
        )
    )
    {
        FatalErrorInFunction
            << "Invalid plicParaboloid coefficients"
            << exit(FatalError);
    }

    checkMesh();
}


// * * * * * * * * * * * * * * Private Member Functions * * * * * * * * * //

void plicParaboloid::checkMesh() const
{
    if (mesh_.nGeometricD() != 3)
    {
        FatalErrorInFunction
            << "This six-coefficient fit requires a 3-D mesh."
            << exit(FatalError);
    }

    for (const polyPatch& patch : mesh_.boundaryMesh())
    {
        if (patch.coupled() && patch.type() != processorPolyPatch::typeName)
        {
            FatalErrorInFunction
                << "Coupled patch " << patch.name()
                << " is unsupported: polygon coordinate transforms are not implemented. "
                << "Ordinary processor patches are supported; cyclic/AMI are not."
                << exit(FatalError);
        }
    }
}


// * * * * * * * * * * * * * * * Member Functions * * * * * * * * * * * * //

void plicParaboloid::correctFromPolygons
(
    const UList<plicParaboloidFit::InterfacePolygons>& interfaces,
    const volScalarField& fallback
)
{
    // Recheck mesh compatibility before building the stencil.
    checkMesh();

    if (interfaces.size() != mesh_.nCells() || &fallback.mesh() != &mesh_
        || fallback.dimensions() != K_.dimensions())
    {
        FatalErrorInFunction
            << "Incompatible polygon, normal or fallback fields"
            << exit(FatalError);
    }

    K_ = fallback;
    status_.primitiveFieldRef() = -1;
    samples_.primitiveFieldRef() = 0;
    condition_.primitiveFieldRef() = 0;
    heightResidual_.primitiveFieldRef() = 0;

    if (storeFitData_)
    {
        fitData_ = plicParaboloidFit::Result();
    }

    // Rebuild the stencil and communication map for the current mesh connectivity.
    CPCCellToCellStencil globalStencil(mesh_);
    extendedCentredCellToCellStencil stencil(globalStencil);
    List<plicParaboloidFit::InterfacePolygons> distributedInterfaces
    (
        mesh_.nCells() + mesh_.nFaces() - mesh_.nInternalFaces()
    );

    forAll(interfaces, i)
    {
        distributedInterfaces[i] = interfaces[i];
    }

    // Physical-boundary slots deliberately remain empty: no ghost PLICs.

    // Distributes variable-length polygon records across processor interfaces.
    stencil.map().distribute(distributedInterfaces);

    forAll(interfaces, celli)
    {
        if (interfaces[celli].polygons.empty())
        {
            continue;
        }

        // List all indices in the stencil for the current cell
        const labelList& indices = stencil.stencil()[celli];

        DynamicList<label> validIndices(indices.size());

        // CPCCellToCellStencil guarantees that index 0 is the target cell.

        for (label index : indices)
        {
            if (!distributedInterfaces[index].polygons.empty())
            {
                validIndices.append(index);
            }
        }

        const UIndirectList<plicParaboloidFit::InterfacePolygons> stencilInterfaces
        (
            distributedInterfaces,
            validIndices
        );
        const plicParaboloidFit::Result fit =
            plicParaboloidFit::fit
            (
                stencilInterfaces,
                0,
                std::cbrt(mesh_.V()[celli]),
                options_
            );
        status_[celli] = fit.status;
        samples_[celli] = fit.usedCells;
        condition_[celli] = fit.condition;
        heightResidual_[celli] = fit.maxHeightResidual;

        if (storeFitData_)
        {
            fitData_[celli] = fit;
        }

        if (fit.status == plicParaboloidFit::success)
        {
            K_[celli] = fit.curvature;
        }
    }

    K_.correctBoundaryConditions();
    status_.correctBoundaryConditions();
    samples_.correctBoundaryConditions();
    condition_.correctBoundaryConditions();
    heightResidual_.correctBoundaryConditions();
}


void plicParaboloid::correctFromReconstruction
(
    reconstructionSchemes& reconstruction,
    const volScalarField& fallback
)
{
    reconstructionSchemes::interface surface = reconstruction.surface();
    correctFromReconstruction(reconstruction, surface, fallback);
}


void plicParaboloid::correctFromReconstruction
(
    reconstructionSchemes& reconstruction,
    const reconstructionSchemes::interface& surface,
    const volScalarField& fallback
)
{
    const pointField& points = surface.points();
    const faceList& faces = surface.surfFaces();
    const labelList& meshCells = surface.meshCells();

    if (faces.size() != meshCells.size())
    {
        FatalErrorInFunction
            << "Interface face and mesh-cell addressing sizes differ"
            << exit(FatalError);
    }

    List<plicParaboloidFit::InterfacePolygons> interfaces(mesh_.nCells());

    forAll(faces, facei)
    {
        const label celli = meshCells[facei];
        const face& f = faces[facei];

        if (celli < 0 || celli >= mesh_.nCells() || f.size() < 3)
        {
            continue;
        }

        pointField& polygon =
            interfaces[celli].polygons.emplace_back(f.size());

        forAll(f, pointi)
        {
            polygon[pointi] = points[f[pointi]];
        }
    }

    // Reconstruction stores area vectors directed into phase 1. The fitting
    // kernel expects unit normals directed from phase 1 to phase 0.
    const volVectorField& normal = reconstruction.normal();

    forAll(interfaces, celli)
    {
        const scalar magnitude = mag(normal[celli]);

        if (magnitude > VSMALL && std::isfinite(magnitude))
        {
            interfaces[celli].normal = -normal[celli] / magnitude;
        }
    }

    correctFromPolygons(interfaces, fallback);
}


void plicParaboloid::writePlicPolygons
(
    const reconstructionSchemes::interface& surface
) const
{
    if (!storeFitData_)
    {
        FatalErrorInFunction
            << "Fit-data storage was not enabled. Set writePlicPolygons true."
            << exit(FatalError);
    }

    const pointField& points = surface.points();
    const faceList& faces = surface.surfFaces();
    const labelList& meshCells = surface.meshCells();

    if (faces.size() != meshCells.size())
    {
        FatalErrorInFunction
            << "PLIC face and mesh-cell addressing sizes differ"
            << exit(FatalError);
    }

    const fileName directory
    (
        //mesh_.time().path()/"postProcessing"/"plicParaboloid"
       // /mesh_.time().timeName()
       mesh_.time().path()/mesh_.time().timeName()
    );
    mkDir(directory);

    const fileName file(directory/"plicPolygons.vtk");
    OFstream stream(file);
    stream.precision(16);
    stream
        << "# vtk DataFile Version 3.0\n"
        << "plicParaboloid reconstructed PLIC polygons and fits\n"
        << "ASCII\n"
        << "DATASET POLYDATA\n"
        << "POINTS " << points.size() << " double\n";

    for (const point& p : points)
    {
        stream << p.x() << ' ' << p.y() << ' ' << p.z() << '\n';
    }

    label polygonListSize = faces.size();
    for (const face& f : faces)
    {
        polygonListSize += f.size();
    }

    stream << "POLYGONS " << faces.size() << ' ' << polygonListSize << '\n';
    for (const face& f : faces)
    {
        stream << f.size();
        for (const label pointi : f)
        {
            stream << ' ' << pointi;
        }
        stream << '\n';
    }

    const globalIndex globalCells(mesh_.nCells());
    stream
        << "CELL_DATA " << faces.size() << '\n'
        << "FIELD PlicData 15\n"
        << "meshCell 1 " << faces.size() << " int\n";

    for (const label celli : meshCells) stream << celli << '\n';

    stream << "globalCell 1 " << faces.size() << " int\n";
    for (const label celli : meshCells)
    {
        stream << globalCells.toGlobal(celli) << '\n';
    }

    stream << "processor 1 " << faces.size() << " int\n";
    forAll(faces, facei) stream << Pstream::myProcNo() << '\n';

    stream << "area 1 " << faces.size() << " double\n";
    for (const label celli : meshCells)
    {
        stream << fitData_[celli].area << '\n';
    }

    auto writeVector = [&](const word& name, auto accessor)
    {
        stream << name << " 3 " << faces.size() << " double\n";
        for (const label celli : meshCells)
        {
            const vector value = accessor(fitData_[celli]);
            stream << value.x() << ' ' << value.y() << ' ' << value.z() << '\n';
        }
    };
    writeVector("origin", [](const auto& fit) { return vector(fit.origin); });
    writeVector("tangent1", [](const auto& fit) { return fit.e1; });
    writeVector("tangent2", [](const auto& fit) { return fit.e2; });
    writeVector("normal", [](const auto& fit) { return fit.normal; });

    auto writeScalar = [&](const word& name, auto accessor)
    {
        stream << name << " 1 " << faces.size() << " double\n";
        for (const label celli : meshCells)
        {
            stream << accessor(celli, fitData_[celli]) << '\n';
        }
    };
    writeScalar
    (
        "constant",
        [](label, const auto& fit)
        {
            return fit.lengthScale*fit.coefficients[0];
        }
    );
    writeScalar
    (
        "linearX",
        [](label, const auto& fit) { return fit.coefficients[1]; }
    );
    writeScalar
    (
        "linearY",
        [](label, const auto& fit) { return fit.coefficients[2]; }
    );
    writeScalar
    (
        "quadraticXX",
        [](label, const auto& fit)
        {
            return fit.lengthScale > VSMALL
                ? fit.coefficients[3]/fit.lengthScale
                : 0;
        }
    );
    writeScalar
    (
        "quadraticXY",
        [](label, const auto& fit)
        {
            return fit.lengthScale > VSMALL
                ? fit.coefficients[4]/fit.lengthScale
                : 0;
        }
    );
    writeScalar
    (
        "quadraticYY",
        [](label, const auto& fit)
        {
            return fit.lengthScale > VSMALL
                ? fit.coefficients[5]/fit.lengthScale
                : 0;
        }
    );
    writeScalar("lengthScale", [](label, const auto& fit) { return fit.lengthScale; });
    //writeScalar("curvature", [&](label celli, const auto&) { return K_[celli]; });
    //writeScalar("status", [&](label celli, const auto&) { return status_[celli]; });
    //writeScalar("samples", [&](label celli, const auto&) { return samples_[celli]; });
    //writeScalar("condition", [&](label celli, const auto&) { return condition_[celli]; });
    //writeScalar
    //(
    //    "heightResidual",
    //    [&](label celli, const auto&) { return heightResidual_[celli]; }
    //);

    Info<< "Wrote " << faces.size() << " PLIC polygons and fit data to "
        << file << nl;
}


void plicParaboloid::write() const
{
    K_.write();
    status_.write();
    samples_.write();
    condition_.write();
    heightResidual_.write();
}

} // End namespace Foam


// ************************************************************************* //
