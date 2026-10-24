/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "standard.H"

#include "constants.H"

const Foam::scalar Rgas = Foam::constant::physicoChemical::R.value();
const Foam::scalar F = Foam::constant::physicoChemical::F.value();

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Thermo, class OtherThermo>
Foam::nernstModels::standard<Thermo, OtherThermo>::standard
(
    const phaseModel& phase1,
    const phaseModel& phase2,
    const dictionary& dict
)
:
    NernstModel<Thermo, OtherThermo>(phase1, phase2, dict),
    phase1_(phase1),
    phase2_(phase2)
{
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class Thermo, class OtherThermo>
Foam::nernstModels::standard<Thermo, OtherThermo>::~standard()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Thermo, class OtherThermo>
void Foam::nernstModels::standard<Thermo, OtherThermo>::correct()
{
    this->deltaH() *= 0.0;
    this->deltaS() *= 0.0;

    const word water = phaseModel::water;

    scalarField& nernst = this->operator()();
    // Only composition enters Qrxn: Ha(p,T) - T*S(p,T) includes EOS pressure
    // effects already. An additional p/pRef factor would count them twice.
    scalarField Qrxn(nernst.size(), 1.0);
    scalarField deltaHS(nernst.size(), 0.0);

    const scalarField& p = this->thermo_.p();
    const scalarField& T = this->thermo_.T();

    forAllConstIter(HashTable<scalar>, this->rxnList(), iter)
    {
        const word& nameI = iter.key();

        if (nameI != "e" && nameI != water)
        {
            label speciesI = this->thermo_.composition().species()[nameI];
            const scalar Wi = this->thermo_.composition().W(speciesI)/1000.0;
            scalar stoiCoeffI = this->rxnList()[nameI];

            forAll(this->deltaH(), cellI)
            {
                this->deltaH()[cellI] += stoiCoeffI
                    *this->thermo_.composition().Ha
                    (
                        speciesI,
                        p[cellI],
                        T[cellI]
                    )
                    *Wi;

                this->deltaS()[cellI] += stoiCoeffI
                    *this->thermo_.composition().S
                    (
                        speciesI,
                        p[cellI],
                        T[cellI]
                    )
                    *Wi;

                deltaHS[cellI] += stoiCoeffI
                    *this->thermo_.composition().S
                    (
                        speciesI,
                        p[cellI],
                        T[cellI]
                    )
                    *Wi*T[cellI];
            }

            const scalarField& X = phase1_.X(nameI);

            Qrxn *= Foam::pow(Foam::max(X, this->residualY()), stoiCoeffI);
        }
    }

    if (this->rxnList().found(water))
    {
        const scalarField& p = this->otherThermo_.p();
        const scalarField& T = this->otherThermo_.T();

        const typename OtherThermo::thermoType& otherLocalThermo
            = this->getLocalThermo(water, this->otherThermo_);

        label speciesI = this->thermo_.composition().species()[water];
        const scalar Wi = this->thermo_.composition().W(speciesI)/1000.0;
        scalar stoiCoeffI = this->rxnList()[water];

        forAll(this->deltaH(), cellI)
        {
            this->deltaH()[cellI]
                += stoiCoeffI*otherLocalThermo.Ha(p[cellI], T[cellI])*Wi;
            this->deltaS()[cellI]
                += stoiCoeffI*otherLocalThermo.S(p[cellI], T[cellI])*Wi;
            deltaHS[cellI] += stoiCoeffI
                *otherLocalThermo.S(p[cellI], T[cellI])*Wi*T[cellI];
        }

        if (phase1_.name() == phase2_.name())
        {
            const scalarField& X = phase1_.X(water);

            Qrxn *= Foam::pow(Foam::max(X, 1.0e-6), stoiCoeffI);
        }
    }

    nernst = -(-(this->deltaH() - deltaHS) - Rgas*T*Foam::log(Qrxn))
        /this->rxnList()["e"]/F;

    Info<< "Nernst " << this->operator()().mesh().name()
        << ": min = " << Foam::min(this->operator()().primitiveField())
        << ", mean = " << Foam::average(this->operator()().primitiveField())
        << ", max = " << Foam::max(this->operator()().primitiveField())
        << endl;
}


// ************************************************************************* //
