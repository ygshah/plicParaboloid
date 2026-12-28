/*---------------------------------------------------------------------------*\
  Copyright (C) 2026 Yash Girish Shah

  Create the fields required for reconstruction and fallback curvature.

  The fallback curvature code is adapted from OpenFOAM's
  interfaceProperties.C for plicParaboloid (2026).
  Copyright (C) 2011-2017 OpenFOAM Foundation
  Copyright (C) 2022 OpenCFD Ltd.
\*---------------------------------------------------------------------------*/

volScalarField alpha
(
    IOobject
    (
        alphaName,
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    ),
    mesh
);

volVectorField U
(
    IOobject
    (
        UName,
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    ),
    mesh
);

surfaceScalarField phi
(
    IOobject
    (
        phiName,
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    fvc::flux(U)
);

const dimensionedScalar deltaN
(
    "deltaN",
    dimless / dimLength,
    1e-8 / std::cbrt(gAverage(mesh.V()))
);

// Match interfaceProperties smoothing without modifying the transported field.
auto talphaForCurvature = tmp<volScalarField>::New(alpha);
volScalarField& alphaForCurvature = talphaForCurvature.ref();

const label nAlphaSmoothCurvature =
    coefficients.getOrDefault<label>("nAlphaSmoothCurvature", 0);

for (label iter = 0; iter < nAlphaSmoothCurvature; ++iter)
{
    alphaForCurvature =
        fvc::average(fvc::interpolate(alphaForCurvature));
}

volVectorField gradAlpha
(
    fvc::grad(alphaForCurvature, "nHat")
);

// Conventional FV estimate, retained wherever no successful fit exists.
surfaceVectorField nf(fvc::interpolate(gradAlpha));
nf /= (mag(nf) + deltaN);

volScalarField fallback("fallbackK", -fvc::div(nf & mesh.Sf()));

// ************************************************************************* //
