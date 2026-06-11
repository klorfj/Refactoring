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
    Foam::DKilnForce

Group
    grpLagrangianIntermediateForceSubModels

Description
    Motion of pellet in a rotary kiln wherein forces are dynamically 
    computed based on an empirical expressions:

    Uax = c0*pi*d*fai*omega/60.0/sin(beta)
    
    Uax = axial moving speed of pellets [m/s]
    d = inner diameter of rotary kiln [m]

    References:
    Akwasi A. Boateng, Rotary Kilns, Transport Phenomena and Transport
    Processes, 2008 by Elsevier Inc.

Usage
    Minimal example by using \c constant/\<CloudProperties\>:
    \verbatim
    subModels
    {
        particleForces
        {
            dKiln
            {
            c0      1.0;
            fai     0.0349;
            beta    0.6981;
            omega   1.66;
            dK      (4.14 5.64 5.64 5.04 5.04);
            dL      (0 1.04 14.6 17.65 33.5);
            }
        }
    }
    \endverbatim

    where the entries mean:
    \table
      Property  | Description                       | Type | Reqd | Deflt
      type      | Type name: dKiln                  | word | yes  | -
      c0        | A empirical constant              |scalar| yes  | -
      fai       | Inclination of rotary kiln        |scalar| yes  | -
      beta      | Angle of repose                   |scalar| yes  | -
      omega     | Rotational speed of rotary kiln   |scalar| yes  | -
      dK        | Inner diameter of kiln       |scalarField| yes  | -
      dL        | Distance to pellet entrance  |scalarField| yes  | -
    \endtable

SourceFiles
    DKilnForce.C

    This submodel is developed by Dr. Lixin Tao (Taoshi Energyteknik) under
    the grant and support of LKAB Sweden (2024).

\*---------------------------------------------------------------------------*/

#ifndef DKilnForce_H
#define DKilnForce_H

#include "ParticleForce.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                    Class DKilnForce Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class DKilnForce
:
    public ParticleForce<CloudType>
{
protected:

    // Protected Data

        //- A constant to fit empirical data
        const scalar c0_;
        
        //- Inclination of rotary kiln [radian]
        const scalar fai_;
            
        //- Angle of repose [radian]
        const scalar beta_;
            
        //- Rotational speed of rotary kiln [rpm]
        const scalar omega_;
        
        //- Inner diameters of rotary kiln along the kiln [m]
        const scalarField dK_;
        
        //- The corresponding distances to the entrance of pellets [m]
        const scalarField dL_;

public:

    //- Runtime type information
    TypeName("dKiln");


    // Constructors

        //- Construct from mesh
        DKilnForce
        (
            CloudType& owner,
            const fvMesh& mesh,
            const dictionary& dict
        );

        //- Construct copy
        DKilnForce(const DKilnForce<CloudType>& kf);

        //- Construct and return a clone
        virtual autoPtr<ParticleForce<CloudType>> clone() const
        {
            return autoPtr<ParticleForce<CloudType>>
            (
                new DKilnForce<CloudType>(*this)
            );
        }


    //- Destructor
    virtual ~DKilnForce() = default;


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
    #include "DKilnForce.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
