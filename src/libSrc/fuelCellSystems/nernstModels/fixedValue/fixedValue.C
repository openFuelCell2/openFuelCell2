/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "fixedValue.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Thermo, class OtherThermo>
Foam::nernstModels::fixedValue<Thermo, OtherThermo>::fixedValue
(
    const phaseModel& phase1,
    const phaseModel& phase2,
    const dictionary& dict
)
:
    NernstModel<Thermo, OtherThermo>(phase1, phase2, dict),
    phase1_(phase1),
    phase2_(phase2),
    E0_("E0", this->operator()().dimensions(), dict),
    pRef_("pRef", dimPressure, dict)
{
    if (pRef_.value() <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "fixedValue pRef must be greater than zero"
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class Thermo, class OtherThermo>
Foam::nernstModels::fixedValue<Thermo, OtherThermo>::~fixedValue()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Thermo, class OtherThermo>
void Foam::nernstModels::fixedValue<Thermo, OtherThermo>::correct()
{
    this->deltaH() *= 0.0;
    this->deltaS() *= 0.0;

    const word water = phaseModel::water;

    scalarField& nernst = this->operator()();
    scalarField Qrxn(nernst.size(), 1.0);

    // Signed gas stoichiometry gives the common-pressure activity factor.
    // Water in a separate condensed phase keeps the existing unit activity.
    scalar gasStoich = 0;

    const scalarField& p = this->thermo_.p();
    const scalarField& T = this->thermo_.T();

    forAll(p, cellI)
    {
        if (p[cellI] <= 0)
        {
            FatalErrorInFunction
                << "fixedValue requires positive absolute pressure; "
                << "cell " << cellI << " in " << phase1_.mesh().name()
                << exit(FatalError);
        }
    }

    forAllConstIter(HashTable<scalar>, this->rxnList(), iter)
    {
        const word& nameI = iter.key();

        if (nameI != "e" && nameI != water)
        {
            label speciesI = this->thermo_.composition().species()[nameI];
            const scalar Wi = this->thermo_.composition().W(speciesI)/1000.0;
            scalar stoiCoeffI = this->rxnList()[nameI];
            gasStoich += stoiCoeffI;

            forAll(this->deltaH(), cellI)
            {
                this->deltaH()[cellI] += stoiCoeffI
                    *this->thermo_.composition().Hc(speciesI)*Wi;

                this->deltaS()[cellI] += stoiCoeffI
                    *this->thermo_.composition().S
                    (
                        speciesI,
                        p[cellI],
                        T[cellI]
                    )
                    *Wi;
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
            this->deltaH()[cellI] += stoiCoeffI*otherLocalThermo.Hc()*Wi;
            this->deltaS()[cellI]
                += stoiCoeffI*otherLocalThermo.S(p[cellI], T[cellI])*Wi;
        }

        if (phase1_.name() == phase2_.name())
        {
            const scalarField& X = phase1_.X(water);
            gasStoich += stoiCoeffI;

            Qrxn *= Foam::pow(Foam::max(X, this->residualY()), stoiCoeffI);
        }
    }

    // Pressure is explicit here: the entropy diagnostics above do not enter
    // the prescribed-E0 voltage. Subtract logs to avoid ratio overflow.
    scalarField logActivity(Foam::log(Qrxn));
    if (gasStoich != 0)
    {
        const scalar logPRef = Foam::log(pRef_.value());
        forAll(logActivity, cellI)
        {
            logActivity[cellI] += gasStoich*(Foam::log(p[cellI]) - logPRef);
        }
    }

    nernst = E0_.value() + Rgas*T*logActivity/this->rxnList()["e"]/F;

    Info<< "Nernst " << this->operator()().mesh().name()
        << ": min = " << Foam::min(this->operator()().primitiveField())
        << ", mean = " << Foam::average(this->operator()().primitiveField())
        << ", max = " << Foam::max(this->operator()().primitiveField())
        << endl;
}


// ************************************************************************* //
