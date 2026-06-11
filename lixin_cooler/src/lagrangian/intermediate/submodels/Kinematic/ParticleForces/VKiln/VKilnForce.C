/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2021 OpenCFD Ltd.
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

    This submodel is developed by Dr. Lixin Tao (Taoshi Energyteknik) under
    the grant and support of LKAB Sweden (2024).

\*---------------------------------------------------------------------------*/

#include "VKilnForce.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::VKilnForce<CloudType>::VKilnForce
(
    CloudType& owner,
    const fvMesh& mesh,
    const dictionary& dict
)
:
    ParticleForce<CloudType>(owner, mesh, dict, typeName, true),
    vK_(this->coeffs().lookup("vK")),
    vL_(this->coeffs().lookup("vL"))
{ }


template<class CloudType>
Foam::VKilnForce<CloudType>::VKilnForce
(
    const VKilnForce<CloudType>& kf
)
:
    ParticleForce<CloudType>(kf),
    vK_(kf.vK_),
    vL_(kf.vL_)
{ }


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
Foam::forceSuSp Foam::VKilnForce<CloudType>::calcCoupled
(
    const typename CloudType::parcelType& p,
    const typename CloudType::parcelType::trackingData& td,
    const scalar dt,
    const scalar mass,
    const scalar Re,
    const scalar muc
) const
{
    const label vK_size = vK_.size();
    const label vL_size = vL_.size();
    if (vK_size < 2 || vL_size < 2)
    {
        FatalErrorInFunction
            << "The size for vK and vL must be greater or equal to 2 "
            << exit(FatalError);
    }
    else if (vK_size != vL_size)
    {
        FatalErrorInFunction
            << "The size of vK must be equal to the size of vL "
            << exit(FatalError);    
    }

    forceSuSp value(Zero);

    const vector Up = p.U();
    const point p0 = p.position0();
    const point p1 = p.position();

    //- Calculation of travel distance of the particle [m]
    const scalar vl = mag(p1 - p0);
    const scalar Umag = mag(Up);
    const scalar vlend = vL_.last();

    //- Calculation of derivative of kiln moving speed against travel distance
    scalar vKvL = 0.0;
    forAll(vL_,i)
    {
        if(vl >= vlend)
        {
            break;
        }
        else if(vl > vL_[i] && vl <= vL_[i+1])
        {
            vKvL = (vK_[i+1]-vK_[i])/(vL_[i+1]-vL_[i]);
            break;
        }    
    }

    value.Su() = mass*vKvL*Up;
    
    if (debug)
    {
        Pout<< "vl = " << vl << " Umag = " << Umag << endl;
    }

    return value;
}


// ************************************************************************* //
