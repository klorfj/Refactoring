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

#include "DKilnForce.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::DKilnForce<CloudType>::DKilnForce
(
    CloudType& owner,
    const fvMesh& mesh,
    const dictionary& dict
)
:
    ParticleForce<CloudType>(owner, mesh, dict, typeName, true),
    c0_(this->coeffs().getScalar("c0")),
    fai_(this->coeffs().getScalar("fai")),
    beta_(this->coeffs().getScalar("beta")),
    omega_(this->coeffs().getScalar("omega")),
    dK_(this->coeffs().lookup("dK")),
    dL_(this->coeffs().lookup("dL"))
{ }


template<class CloudType>
Foam::DKilnForce<CloudType>::DKilnForce
(
    const DKilnForce<CloudType>& kf
)
:
    ParticleForce<CloudType>(kf),
    c0_(kf.c0_),
    fai_(kf.fai_),
    beta_(kf.beta_),
    omega_(kf.omega_),
    dK_(kf.dK_),
    dL_(kf.dL_)
{ }


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
Foam::forceSuSp Foam::DKilnForce<CloudType>::calcCoupled
(
    const typename CloudType::parcelType& p,
    const typename CloudType::parcelType::trackingData& td,
    const scalar dt,
    const scalar mass,
    const scalar Re,
    const scalar muc
) const
{
    const label dK_size = dK_.size();
    const label dL_size = dL_.size();
    if (dK_size < 2 || dL_size < 2)
    {
        FatalErrorInFunction
            << "The size for dK and dL must be greater or equal to 2 "
            << exit(FatalError);
    }
    else if (dK_size != dL_size)
    {
        FatalErrorInFunction
            << "The size of dK must be equal to the size of dL "
            << exit(FatalError);    
    }

    forceSuSp value(Zero);

    const vector Up = p.U();
    const point p0 = p.position0();
    const point p1 = p.position();

    //- Calculation of travel distance of the particle [m]
    const scalar dl = mag(p1 - p0);
    const scalar Umag = mag(Up);

    const scalar c1 = c0_*constant::mathematical::pi*fai_*omega_
            /60.0/std::sin(beta_);
    const scalar dlend = dL_.last();

    //- Calculation of derivative of kiln diameter against travel distance
    scalar dKdL = 0.0;
    forAll(dL_,i)
    {
        if(dl >= dlend)
        {
            break;
        }
        else if(dl > dL_[i] && dl <= dL_[i+1])
        {
            dKdL = (dK_[i+1]-dK_[i])/(dL_[i+1]-dL_[i]);
            break;
        }    
    }

    value.Su() = mass*c1*dKdL*Up;
    
    if (debug)
    {
        Pout<< "dl = " << dl << " Umag = " << Umag << endl;
    }

    return value;
}


// ************************************************************************* //
