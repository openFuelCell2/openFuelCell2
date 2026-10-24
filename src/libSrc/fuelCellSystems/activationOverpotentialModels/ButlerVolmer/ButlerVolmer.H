/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::activationOverpotentialModels::ButlerVolmer

Description
    Reversible Butler-Volmer kinetics with bounded exponential arguments and
    activation overpotential. Updates reaction-current sources and their
    Newton linearization in the coupled electric sub-meshes.

SourceFiles
    ButlerVolmer.C
\*---------------------------------------------------------------------------*/

#ifndef ButlerVolmer_H
#define ButlerVolmer_H

#include "ActivationOverpotentialModelTemplate.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class phaseModel;

namespace activationOverpotentialModels
{

/*---------------------------------------------------------------------------*\
                           Class ButlerVolmer Declaration
\*---------------------------------------------------------------------------*/
template<class Thermo>
class ButlerVolmer
:
    public ActivationOverpotentialModel<Thermo>
{
    // Private data

        //- Upper bound on the magnitude of the exponent argument
        //  n alpha F eta / (R T) applied to both the anodic and cathodic
        //  Boltzmann factors. exp(709) is the double-precision overflow
        //  limit, so an unbounded argument turns a transiently large
        //  overpotential into inf and then into a hardware floating point
        //  exception. The bound is a numerical safety net: it is inactive
        //  whenever |eta| stays below ~maxExpArg R T / (n alpha F).
        scalar maxExpArg_;

        //- Upper bound on the magnitude of the activation overpotential (V).
        //  Bounding the exponent alone is not sufficient: the activation heat
        //  source posted to the energy equation is j*eta, and an unconverged
        //  potential field can make eta enormous while the clamped j stays
        //  finite, so j*eta still overflows and destroys the temperature field.
        //  A real cell never exceeds a few volts of activation overpotential, so
        //  this bound is inactive for any converged solution.
        scalar maxEta_;


public:
    //- Runtime type information
    TypeName("ButlerVolmer");

    // Constructors

        //- Construct the model from field data and dictionary settings.
        ButlerVolmer(const phaseModel& phase, const dictionary& dict);

    //- Destructor
    virtual ~ButlerVolmer();


    // Member Functions

        //- Update the model using the current fields and coefficients.
        virtual void correct();
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} // End namespace activationOverpotentialModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
#include "ButlerVolmer.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
