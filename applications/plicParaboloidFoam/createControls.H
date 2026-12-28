/*---------------------------------------------------------------------------*\
  Copyright (C) 2026 Yash Girish Shah

  Read field names and curvature controls.
\*---------------------------------------------------------------------------*/

const word alphaName = args.getOrDefault<word>("alpha", "alpha.water");
const word UName = args.getOrDefault<word>("U", "U");
const word phiName = args.getOrDefault<word>("phi", "phi");

IOdictionary coefficients
(
    IOobject
    (
        "plicParaboloidDict",
        runTime.system(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

const bool writePlicPolygons =
    coefficients.getOrDefault<bool>("writePlicPolygons", false);

// ************************************************************************* //
