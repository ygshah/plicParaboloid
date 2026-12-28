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

Application
    plicParaboloidFoam

Description
    Compute PLIC polygon-integral paraboloid curvature from a geometric-VoF
    reconstruction. Write curvature and fit diagnostics.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "plicParaboloid.H"
#include "reconstructionSchemes.H"
#include "timeSelector.H"
#include "globalIndex.H"
#include "OFstream.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * Main * * * * * * * * * * * * * * * //

int main(int argc, char* argv[])
{
    #include "addOptions.H"
    #include "setRootCase.H"
    #include "createTime.H"

    const instantList times = timeSelector::select0(runTime, args);

    #include "createMesh.H"
    #include "createControls.H"

    forAll(times, timei)
    {
        runTime.setTime(times[timei], timei);
        mesh.readUpdate();
        Info << "Time = " << runTime.timeName() << nl;

        #include "createFields.H"
        #include "calculateCurvature.H"
        #include "reportFitStatistics.H"
    }

    Info << "End" << nl;

    return 0;
}


// ************************************************************************* //
