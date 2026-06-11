/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2018 OpenCFD Ltd.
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

\*---------------------------------------------------------------------------*/

#include "basicMyHeterogeneousReactingParcel.H"
#include "Cloud.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    //defineTemplateTypeNameAndDebug(basicMyHeterogeneousReactingParcel, 0);
    //defineTemplateTypeNameAndDebug(Cloud<basicMyHeterogeneousReactingParcel>, 0);

    // Each layer of the chain that uses MyKinematicParcel needs instantiating

    // Layer 1 — your custom kinematic base
    defineTemplateTypeNameAndDebugWithName
    (
        MyKinematicParcel<particle>,
        "myKinematicParcel",
        0
    );

    // Layer 2 — thermo on top of your base
    defineTemplateTypeNameAndDebugWithName
    (
        ThermoParcel<MyKinematicParcel<particle>>,
        "thermoParcel",
        0
    );

    // Layer 3 — reacting on top of thermo
    defineTemplateTypeNameAndDebugWithName
    (
        ReactingParcel<ThermoParcel<MyKinematicParcel<particle>>>,
        "reactingParcel",
        0
    );

    // Layer 4 — your top-level parcel
    defineTemplateTypeNameAndDebugWithName
    (
        MyReactingHeterogeneousParcel
        <
        ReactingParcel<ThermoParcel<MyKinematicParcel<particle>>>
        >,
        "myReactingHeterogeneousParcel",
        0
    );

    // Cloud layers
    // Each layer of the chain that uses MyKinematicParcel needs instantiating

    // Layer 1 — your custom kinematic base
    defineTemplateTypeNameAndDebugWithName
    (
        Cloud<MyKinematicParcel<particle>>,
        "myKinematicParcelCloud",
        0
    );

    // Layer 2 — thermo on top of your base
    defineTemplateTypeNameAndDebugWithName
    (
        Cloud<ThermoParcel<MyKinematicParcel<particle>>>,
        "thermoParcelCloud",
        0
    );

    // Layer 3 — reacting on top of thermo
    defineTemplateTypeNameAndDebugWithName
    (
        Cloud<ReactingParcel<ThermoParcel<MyKinematicParcel<particle>>>>,
        "reactingParcelCloud",
        0
    );

    // Layer 4 — your top-level parcel
    defineTemplateTypeNameAndDebugWithName
    (
        Cloud<MyReactingHeterogeneousParcel
        <
        ReactingParcel<ThermoParcel<MyKinematicParcel<particle>>>
        >
        >,
        "myReactingHeterogeneousParcelCloud",
        0
    );
}


// ************************************************************************* //
