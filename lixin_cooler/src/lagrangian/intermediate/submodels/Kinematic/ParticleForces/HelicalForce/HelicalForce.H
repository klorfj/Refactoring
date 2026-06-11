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
    Foam::HelicalForce

Group
    grpLagrangianIntermediateForceSubModels

Description
    This submodel is developed to designate and implement a new approach with
    which the specified Lagrangian parcels can be introduced into the 
    computational domain to follow a helical trajectory about a rotation axis.

Usage
    Minimal example by using \c constant/\<CloudProperties\>:
    \verbatim
    subModels
    {
        particleForces
        {
            helical
            {
                axisPoint      (0 0 0);
                axisDir        (0 -1 0);
                omega          0.003;
                Uaxial         0;
                tauRotational  0.1;
                tauAxial       0.1;
                radialDamping  50;
            }
        }
    \endverbatim

    where the entries mean:
    \table
      Property      | Description                       | Type | Reqd | Deflt
      type          | Type name: helical                | word | yes  | -
      axisPoint     | Point on the rotational axis      |vector| yes  | -
      axisDir       | Direction of the rotation axis    |vector| yes  | -
      omega         | Rotational speed of parcel        |scalar| yes  | -
      Uaxial        | Axial speed of parcel             |scalar| yes  | -
      tauRotational | Axial speed servo time constant   |scalar| yes  | -
      tauAxial    |Tangential speed servo time constant |scalar| yes  | -
      radialDamping | Radial damping constant           |scalar| yes  | -
    \endtable

SourceFiles
    HelicalForce.C

    This submodel is developed by Dr. Lixin Tao (Taoshi Energiteknik) under
    the grant and support of LKAB Sweden (2025).

\*---------------------------------------------------------------------------*/

#ifndef HelicalForce_H
#define HelicalForce_H

#include "ParticleForce.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                    Class HelicalForce Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class HelicalForce
:
    public ParticleForce<CloudType>
{
    // Private Data

        //- Point on the rotational axis,
        const vector axisPoint_;

        //- Direction of the rotation axis,
        const vector axisDir_;

        //- Rotational speed of the parcel about the rotational axis [rad/s]
        const scalar omega_;

        //- Axial speed of the parcel in the rotation axis direction [m/s]
        const scalar Uaxial_;

        //- Time-scale constant for the tangential feedback acceleration to
        //- keep the parcel's tangential velocity equal to the prescribed
        //- rotational speed around the rotational axis, if need be [s]
        const scalar tauRotational_;

        //- Time-scale constant for the axial feedback acceleration to keep
        //- the parcel's velocity along the axis equal to zero, if need be [s]
        const scalar tauAxial_;

        //- Radial damping coefficient to suppress radial oscillations [1/s]
        //  e.g. 50 for strong damping
        const scalar radialDamping_;

public:

    //- Runtime type information
    TypeName("helical");


    // Constructors

        //- Construct from mesh
        HelicalForce
        (
            CloudType& owner,
            const fvMesh& mesh,
            const dictionary& dict
        );

        //- Construct copy
        HelicalForce(const HelicalForce<CloudType>& kf);

        //- Construct and return a clone
        virtual autoPtr<ParticleForce<CloudType>> clone() const
        {
            return autoPtr<ParticleForce<CloudType>>
            (
                new HelicalForce<CloudType>(*this)
            );
        }


    //- Destructor
    virtual ~HelicalForce() = default;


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
    #include "HelicalForce.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

