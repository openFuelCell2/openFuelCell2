/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "utilizationInletVelocityFvPatchVectorField.H"
#include "fvPatchFieldMapper.H"
#include "rhoReactionThermo.H"
#include "basicSpecieMixture.H"
#include "Function1.H"
#include "physicoChemicalConstants.H"
#include "fvMesh.H"
#include "surfaceFields.H"
#include "addToRunTimeSelectionTable.H"

Foam::utilizationInletVelocityFvPatchVectorField::
utilizationInletVelocityFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& f
)
:
    fixedValueFvPatchVectorField(p, f),
    settings_()
{
}


Foam::utilizationInletVelocityFvPatchVectorField::
utilizationInletVelocityFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& f,
    const dictionary& dict
)
:
    fixedValueFvPatchVectorField(p, f, dict),
    settings_(dict)
{
    settings_.remove("type");
    settings_.remove("value");
    settings_.remove("patchType");
    const scalar utilization(settings_.get<scalar>("utilization"));
    const scalar electrons(settings_.get<scalar>("electronNumber"));
    const scalar fraction(settings_.getOrDefault<scalar>("currentFraction", 1));
    if
    (
        utilization <= 0 || utilization > 1 || electrons <= 0 || fraction <= 0
     || fraction > 1
    )
    {
        FatalIOErrorInFunction(dict)
            << "Require 0 < utilization <= 1, electronNumber > 0 and "
            << "0 < currentFraction <= 1" << exit(FatalIOError);
    }
    if (settings_.found("current") == settings_.found("electricRegion"))
    {
        FatalIOErrorInFunction(dict)
            << "Specify exactly one of current (A, Function1) or electricRegion"
            << exit(FatalIOError);
    }
}


Foam::utilizationInletVelocityFvPatchVectorField::
utilizationInletVelocityFvPatchVectorField
(
    const utilizationInletVelocityFvPatchVectorField& rhs,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& f,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchVectorField(rhs, p, f, mapper),
    settings_(rhs.settings_)
{
}


Foam::utilizationInletVelocityFvPatchVectorField::
utilizationInletVelocityFvPatchVectorField
(
    const utilizationInletVelocityFvPatchVectorField& rhs,
    const DimensionedField<vector, volMesh>& f
)
:
    fixedValueFvPatchVectorField(rhs, f),
    settings_(rhs.settings_)
{
}


Foam::scalar
Foam::utilizationInletVelocityFvPatchVectorField::referenceCurrent() const
{
    if (settings_.found("current"))
    {
        return Function1<scalar>::New("current", settings_, &db())
            ->value(db().time().value());
    }
    const word region(settings_.get<word>("electricRegion"));
    const IOdictionary parent
    (
        IOobject
        (
            "regionProperties",
            db().time().constant(),
            db().time(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );
    const dictionary& control
        = parent.subDict("electricControls").subDict(region);
    if (control.get<word>("mode") != "galvanostatic")
    {
        FatalIOErrorInFunction(control)
            << "Automatic utilization flow requires galvanostatic control; "
            << "otherwise provide an explicit current Function1"
            << exit(FatalIOError);
    }
    const fvMesh& electric = db().time().lookupObject<fvMesh>(region);
    const word collector(control.get<word>("patchName"));
    const label id = electric.boundaryMesh().findPatchID(collector);
    if (id < 0)
    {
        FatalIOErrorInFunction(control)
            << "Unknown collector patch " << collector << exit(FatalIOError);
    }
    return Function1<scalar>::New("ibar", control, &electric)
               ->value(db().time().value())
        *gSum(electric.magSf().boundaryField()[id]);
}


void Foam::utilizationInletVelocityFvPatchVectorField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const word phase(internalField().group());
    const rhoReactionThermo& thermo = db().lookupObject<rhoReactionThermo>
    (
        IOobject::groupName("thermophysicalProperties", phase)
    );
    const basicSpecieMixture& composition = thermo.composition();
    const word specie(settings_.get<word>("species"));
    const label speciesID = composition.species()[specie];
    const scalarField& Y
        = composition.Y()[speciesID].boundaryField()[patch().index()];
    const tmp<volScalarField> rho(thermo.rho());
    const scalarField& density = rho().boundaryField()[patch().index()];
    scalarField alpha(patch().size(), 1);
    const word alphaName(IOobject::groupName("alpha", phase));
    if (db().foundObject<volScalarField>(alphaName))
    {
        alpha = db().lookupObject<volScalarField>(alphaName)
                    .boundaryField()[patch().index()];
    }

    const scalar current = referenceCurrent();

    // W is kg/kmol; Faraday's constant is C/mol.
    const scalar requiredMass = mag(current)
        *settings_.getOrDefault<scalar>("currentFraction", 1)
        *composition.W(speciesID)*1e-3
        /(constant::physicoChemical::F.value()
           *settings_.get<scalar>("electronNumber")
           *settings_.get<scalar>("utilization"));
    const scalar capacity = gSum(alpha*density*Y*patch().magSf());
    if (capacity <= VSMALL)
    {
        FatalErrorInFunction
            << "Utilization inlet has no positive reactant mass capacity"
            << exit(FatalError);
    }
    const scalar speed = requiredMass/capacity;
    operator==(-patch().nf()*speed);
    Info<< "utilizationInletVelocity " << patch().name() << ": current "
        << current << " A, reactantMassFlow " << requiredMass
        << " kg/s, speed " << speed << " m/s" << endl;
    fixedValueFvPatchVectorField::updateCoeffs();
}


void Foam::utilizationInletVelocityFvPatchVectorField::write(Ostream& os) const
{
    fvPatchField<vector>::write(os);
    settings_.write(os, false);
    writeEntry("value", os);
}


namespace Foam
{
makePatchTypeField
(
    fvPatchVectorField,
    utilizationInletVelocityFvPatchVectorField
);
}
