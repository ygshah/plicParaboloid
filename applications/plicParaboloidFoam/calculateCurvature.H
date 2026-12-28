/*---------------------------------------------------------------------------*\
  Copyright (C) 2026 Yash Girish Shah

  Reconstruct the interface and calculate plicParaboloid curvature.
\*---------------------------------------------------------------------------*/

autoPtr<reconstructionSchemes> reconstruction =
    reconstructionSchemes::New(alpha, phi, U, coefficients);

const reconstructionSchemes::interface plicSurface = reconstruction->surface();

plicParaboloid curvature(mesh, coefficients);
curvature.correctFromReconstruction(reconstruction(), plicSurface, fallback);

if (writePlicPolygons)
{
    curvature.writePlicPolygons(plicSurface);
}

fallback.write();
curvature.write();

// ************************************************************************* //
