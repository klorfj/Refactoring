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

Class
    Foam::VKilnForce

Group
    grpLagrangianIntermediateForceSubModels

Description
    Motion of pellet in a rotary kiln wherein forces are dynamically 
    computed based on the user input of a profile for axial moving speed of 
    pellets in a ratory kiln.

Usage
    Minimal example by using \c constant/\<CloudProperties\>:
    \verbatim
    subModels
    {
        particleForces
        {
            vKiln
            {
            vK      (0.0156304 0.0212936 0.0212936 0.019028 0.019028);
            vL      (0 1.04 14.6 17.65 33.5);            
            }
        }
    }
    \endverbatim

    where the entries mean:
    \table
      Property| Description                         | Type | Reqd | Deflt
      type    | Type name: vKiln                    | word | yes  | -
      vK      | Axial moving speed of pellets  |scalarField| yes  | -
      vL      | Distance to pellet entrance    |scalarField| yes  | -
    \endtable

SourceFiles
    VKilnForce.C

    This submodel is developed by Dr. Lixin Tao (Taoshi Energyteknik) under
    the grant and support of LKAB Sweden (2024).

\*---------------------------------------------------------------------------*/

#ifndef VKilnForce_H
#define VKilnForce_H

#include "ParticleForce.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                    Class VKilnForce Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class VKilnForce
:
    public ParticleForce<CloudType>
{
protected:

    // Protected Data
        
        //- Axial moving speed of pellets in a rotary kiln along the kiln [m/s]
        const scalarField vK_;
        
        //- The distances to the entrance of rotary kiln [m]
        const scalarField vL_;

public:

    //- Runtime type information
    TypeName("vKiln");


    // Constructors

        //- Construct from mesh
        VKilnForce
        (
            CloudType& owner,
            const fvMesh& mesh,
            const dictionary& dict
        );

        //- Construct copy
        VKilnForce(const VKilnForce<CloudType>& kf);

        //- Construct and return a clone
        virtual autoPtr<ParticleForce<CloudType>> clone() const
        {
            return autoPtr<ParticleForce<CloudType>>
            (
                new VKilnForce<CloudType>(*this)
            );
        }


    //- Destructor
    virtual ~VKilnForce() = default;


    // Member Functions

        // Evaluation

            //- Calculate the non-coupled force
            virtual forceSuSp calcCoupled
            (
                const typename CloudType::parcelType& p,
                const typename CloudType::parcelType::trackingData& td,
                const scalar dt,
                const scalar mass,
                const scalar Re,
                const scalar muc
            ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "VKilnForce.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
