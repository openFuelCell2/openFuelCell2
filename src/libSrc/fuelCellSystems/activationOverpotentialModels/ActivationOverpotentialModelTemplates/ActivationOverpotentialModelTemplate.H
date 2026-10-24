/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::ActivationOverpotentialModel

Description
    Thermodynamic template adapter for runtime-selected
    activation-overpotential models. Provides typed phase access while
    preserving the common charge-source interface.

SourceFiles
    ActivationOverpotentialModelTemplate.C
\*---------------------------------------------------------------------------*/

#ifndef ActivationOverpotentialModelTemplate_H
#define ActivationOverpotentialModelTemplate_H

#include "activationOverpotentialModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class phaseModel;

template<class ThermoType> class pureMixture;
template<class ThermoType> class multiComponentMixture;

/*---------------------------------------------------------------------------*\
                           Class ActivationOverpotentialModel Declaration
\*---------------------------------------------------------------------------*/
template<class Thermo>
class ActivationOverpotentialModel
:
    public activationOverpotentialModel
{
protected:
        //- Thermo
        const Thermo& thermo_;

    // Private member functions

        //- Get a reference to the local thermo for a pure mixture
        template<class ThermoType>
        const typename pureMixture<ThermoType>::thermoType& getLocalThermo
        (
            const word& speciesName,
            const pureMixture<ThermoType>& globalThermo
        ) const;

        //- Get a reference to the local thermo for a multi component mixture
        template<class ThermoType>
        const typename multiComponentMixture<ThermoType>::thermoType&
        getLocalThermo
        (
            const word& speciesName,
            const multiComponentMixture<ThermoType>& globalThermo
        ) const;

public:
    // Constructors

        //- Construct the model from field data and dictionary settings.
        ActivationOverpotentialModel
        (
            const phaseModel& phase,
            const dictionary& dict
        );

    //- Destructor
    virtual ~ActivationOverpotentialModel();
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Instantiation for multi-component-multi-component pairs
#define makeActivationOverpotentialType(Type, Thermo, Comp, Mix, Phys)         \
                                                                               \
    typedef Thermo<Comp, SpecieMixture<Mix<Phys>>>                             \
        Type##Thermo##Comp##Mix##Phys;                                         \
                                                                               \
    addActivationOverpotentialToRunTimeSelectionTable(                         \
        Type, Type##Thermo##Comp##Mix##Phys                                    \
    )

// Addition to the run-time selection table
#define addActivationOverpotentialToRunTimeSelectionTable(Type, Thermo)        \
                                                                               \
    typedef Type<Thermo> Type##Thermo;                                         \
                                                                               \
    defineTemplateTypeNameAndDebugWithName(                                    \
        Type##Thermo,                                                          \
        (word(Type##Thermo::typeName_()) + "<" + word(Thermo::typeName) + ">") \
            .c_str(),                                                          \
        0                                                                      \
    );                                                                         \
                                                                               \
    addToRunTimeSelectionTable(                                                \
        activationOverpotentialModel, Type##Thermo, dictionary                 \
    )

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
#include "ActivationOverpotentialModelTemplate.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
