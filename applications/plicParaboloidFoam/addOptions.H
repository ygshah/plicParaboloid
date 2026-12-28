/*---------------------------------------------------------------------------*\
  Copyright (C) 2026 Yash Girish Shah

  Register command-line options.
\*---------------------------------------------------------------------------*/

argList::addNote
(
    "Compute PLIC polygon-integral paraboloid curvature from a geometric-VoF "
    "reconstruction."
);

argList::addOption
(
    "alpha",
    "name",
    "Volume fraction field (default alpha.water)"
);

argList::addOption("U", "name", "Velocity field (default U)");
argList::addOption("phi", "name", "Flux field (default phi)");
timeSelector::addOptions();

// ************************************************************************* //
