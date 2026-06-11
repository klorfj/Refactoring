/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

    This file is modified by Dr. Lixin Tao (Taoshi Energyteknik) under
    the grant and support of LKAB Sweden (2024).

\*---------------------------------------------------------------------------*/

#ifndef makeMyParcelForces_H
#define makeMyParcelForces_H

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//#include "SphereDragForce.H"
//#include "NonSphereDragForce.H"
//
//#include "SaffmanMeiLiftForce.H"
//#include "TomiyamaDragForce.H"
//#include "TomiyamaLiftForce.H"
//
//#include "GravityForce.H"
//#include "NonInertialFrameForce.H"
//#include "ParamagneticForce.H"
//#include "PressureGradientForce.H"
//#include "SRFForce.H"
//#include "VirtualMassForce.H"

#include "DKilnForce.H"
#include "VKilnForce.H"
#include "HelicalForce.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#define makeMyParcelForces(CloudType)                                      \
    makeParticleForceModel(CloudType);                                         \
    makeParticleForceModelType(DKilnForce, CloudType);                         \
    makeParticleForceModelType(VKilnForce, CloudType);                         \
    makeParticleForceModelType(HelicalForce, CloudType);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
