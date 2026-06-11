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

    This submodel is developed by Dr. Lixin Tao (Taoshi Energiteknik) under
    the grant and support of LKAB Sweden (2025).

\*---------------------------------------------------------------------------*/

#include "HelicalForce.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::HelicalForce<CloudType>::HelicalForce
(
    CloudType& owner,
    const fvMesh& mesh,
    const dictionary& dict
)
:
    ParticleForce<CloudType>(owner, mesh, dict, typeName, true),
    axisPoint_(this->coeffs().lookup("axisPoint")),
    axisDir_(this->coeffs().lookup("axisDir")),
    omega_(this->coeffs().getScalar("omega")),
    Uaxial_(this->coeffs().getScalar("Uaxial")),
    tauRotational_(this->coeffs().getScalar("tauRotational")),
    tauAxial_(this->coeffs().getScalar("tauAxial")),
    radialDamping_(this->coeffs().getScalar("radialDamping"))
{}


template<class CloudType>
Foam::HelicalForce<CloudType>::HelicalForce
(
    const HelicalForce<CloudType>& kf
)
:
    ParticleForce<CloudType>(kf),
    axisPoint_(kf.axisPoint_),
    axisDir_(kf.axisDir_),
    omega_(kf.omega_),
    Uaxial_(kf.Uaxial_),
    tauRotational_(kf.tauRotational_),
    tauAxial_(kf.tauAxial_),
    radialDamping_(kf.radialDamping_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
Foam::forceSuSp Foam::HelicalForce<CloudType>::calcCoupled
(
    const typename CloudType::parcelType& p,
    const typename CloudType::parcelType::trackingData& td,
    const scalar dt,
    const scalar mass,
    const scalar Re,
    const scalar muc
) const
{
    const vector e(normalised(axisDir_));
    const vector& X = p.position();
    const vector& U = p.U();

    // Calculate the radial distance between the parcel and rotational axis [m]
    const vector axisPoint(axisPoint_);
    const scalar s = e & (X - axisPoint);  // axial projection
    const vector Pax = axisPoint + s*e;    // closest point on rotational axis
    vector R = X - Pax;                    // radial vector
    scalar r = mag(R);                     // radius, r =|R|

    // Calculate the unit vector of the radial vector, Rhat
    vector Rhat(vector::zero);
    if (r > SMALL)  // if parcel is farther than VSMALL from rotational axis
    {
        Rhat = R/r;
    }
    else  // if parcel is effectively on the rotational axis, pick something
    {
        r = SMALL;
        Rhat = R/r;
    }

    // Calculate the velocity components of the parcel
    const scalar Uaxial = U & e;
    const vector Utransverse(U - Uaxial*e);
    const scalar Uradial = Utransverse & Rhat;
    const vector Utangent(Utransverse - Uradial*Rhat);
    const scalar Utangential = mag(Utangent);

    // Accumulate the acceleration components for the parcel
    const scalar omega = omega_;
    // Centripetal acceleration: directed inward toward the axis of rotation
    // The negative sign ensures the acceleration points from the parcel's
    // position toward the axis.
    vector a(-sqr(omega)*R);
    
    // Adjust for the desired tangential velocity
    if (tauRotational_ < SMALL)
    {
        FatalIOErrorInFunction(this->coeffs())
        << "tauRotational cannot be zero or negative" << nl
        << "tauRotational: " << tauRotational_ << nl
        << endl;
    }
    else
    {
        const scalar tau = tauRotational_;
        const vector UtangentDesired(omega*(e^R));
        a += (UtangentDesired - Utangent)/tau;
    }
    
    // Adjust for the desired axial velocity
    if (tauAxial_ < SMALL)
    {
        FatalIOErrorInFunction(this->coeffs())
        << "tauAxial cannot be zero or negative" << nl
        << "tauAxial: " << tauAxial_ << nl
        << endl;
    }
    else
    {
        const scalar tau = tauAxial_;
        const scalar UaxialDesired = Uaxial_;
        a += ((UaxialDesired - Uaxial)/tau)*e;
    }
    
    // Apply radial damping to suppress radial oscillations
    const scalar damper = radialDamping_;
    if (damper > SMALL)
    {
        a += (-damper*Uradial)*Rhat;
    }

    if (debug)
    {
        if (debug)
        {
            // --- Class member variables (check for garbage -> uninitialized) ---
            Pout << "=== HelicalForce::calcCoupled ===" << nl
                << "  [members]" << nl
                << "    axisDir_       = " << axisDir_ << nl
                << "    axisPoint_     = " << axisPoint_ << nl
                << "    omega_         = " << omega_ << nl
                << "    tauRotational_ = " << tauRotational_ << nl
                << "    tauAxial_      = " << tauAxial_ << nl
                << "    Uaxial_        = " << Uaxial_ << nl
                << "    radialDamping_ = " << radialDamping_ << nl

                // --- Derived geometry (check axis projection) ---
                << "  [geometry]" << nl
                << "    X              = " << X << nl
                << "    e (normalised) = " << e << nl
                << "    s (axial proj) = " << s << nl
                << "    Pax            = " << Pax << nl
                << "    R              = " << R << nl
                << "    r              = " << r << nl
                << "    Rhat           = " << Rhat << nl

                // --- Velocity decomposition ---
                << "  [velocity]" << nl
                << "    U              = " << U << nl
                << "    Uaxial         = " << Uaxial << nl
                << "    Utransverse    = " << Utransverse << nl
                << "    Uradial        = " << Uradial << nl
                << "    Utangent       = " << Utangent << nl
                << "    Utangential    = " << Utangential << nl

                // --- Desired targets ---
                << "  [targets]" << nl
                << "    UtangentDesired= " << (omega_ * (e ^ R)) << nl
                << "    UaxialDesired  = " << Uaxial_ << nl

                // --- Final acceleration ---
                << "  [result]" << nl
                << "    a              = " << a << nl
                << "    mass*a         = " << mass * a << nl
                << endl;
        }
    }

    return forceSuSp(mass*a, Zero);
}


// ************************************************************************* //

