/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "compositionInput.H"
#include "fvMesh.H"
#include "IOdictionary.H"
#include "volFields.H"
#include "inletOutletFvPatchFields.H"
#include "fixedGradientFvPatchFields.H"
#include "IFstream.H"
#include "DynamicList.H"

namespace Foam
{
namespace
{
//- Patch types whose X values can be converted without a new boundary model.
const wordList convertiblePatchTypes
(
    { "fixedValue",
      "zeroGradient",
      "inletOutlet",
      "fixedGradient",
      "empty",
      "symmetry",
      "symmetryPlane",
      "wedge" }
);

// Convert a complete or mixed Y/X composition, enforcing both closures.
void massFractions
(
    scalarField& input,
    const scalarField& weights,
    const boolList& massInput
)
{
    scalar sumX = 0, sumXW = 0, sumYoverW = 0;
    bool hasMass = false;
    forAll(input, i)
    {
        if (input[i] < 0 || input[i] > 1)
        {
            FatalErrorInFunction << "Invalid Y/X fraction " << input[i]
                << "; expected a value in [0,1]"
                << exit(FatalError);
        }
        if (massInput[i])
        {
            hasMass = true;
            sumYoverW += input[i]/weights[i];
        }
        else
        {
            sumX += input[i];
            sumXW += input[i]*weights[i];
        }
    }
    scalar W = sumXW;
    if (hasMass)
    {
        W = sumYoverW > VSMALL ? (1 - sumX)/sumYoverW : -1;
    }
    else if (mag(sumX - 1) > 1e-6)
    {
        FatalErrorInFunction
            << "Mole fractions must sum to one; sum(X) = " << sumX
            << exit(FatalError);
    }
    if (W <= VSMALL)
    {
        FatalErrorInFunction
            << "Cannot convert inconsistent or empty Y/X composition"
            << exit(FatalError);
    }
    forAll(input, i)
    {
        if (!massInput[i])
        {
            input[i] *= weights[i]/W;
        }
    }
    if (mag(sum(input) - 1) > 1e-6)
    {
        FatalErrorInFunction
            << "Inconsistent mixed Y/X inputs: converted mass fractions sum to "
            << sum(input) << "; supply mutually consistent fractions"
            << exit(FatalError);
    }
}


//- Restrict static X conversion to compatible native patch fields.
void checkBoundary(const volScalarField& field)
{
    forAll(field.boundaryField(), patchi)
    {
        const fvPatchScalarField& p = field.boundaryField()[patchi];
        if (!p.coupled() && !convertiblePatchTypes.found(p.type()))
        {
            FatalErrorInFunction
                << "X input boundary type " << p.type()
                << " is not supported for conversion on " << p.patch().name()
                << "; use fixedValue/inletOutlet or provide a Y field"
                << exit(FatalError);
        }
        if
        (
            isA<fixedGradientFvPatchScalarField>(p)
         && gMax
            (
                mag
                (
                    refCast<const fixedGradientFvPatchScalarField>(p).gradient()
                )
            )
                > SMALL
        )
        {
            FatalErrorInFunction
                << "Nonzero X gradients require coupled conversion; "
                << "provide Y gradients instead" << exit(FatalError);
        }
    }
}


//- Convert cell, patch and inletOutlet inflow compositions before writing Y.
void convertFields
(
    const scalarField& weights,
    const boolList& massInput,
    const PtrList<volScalarField>& input,
    PtrList<volScalarField>& output
)
{
    const fvMesh& mesh = input[0].mesh();
    scalarField values(input.size());
    forAll(mesh.C(), celli)
    {
        forAll(input, i)
        {
            values[i] = input[i][celli];
        }
        massFractions(values, weights, massInput);
        forAll(output, i)
        {
            output[i].primitiveFieldRef()[celli] = values[i];
        }
    }
    forAll(mesh.boundary(), patchi)
    {
        DynamicList<label> inletSpecies;
        forAll(input, i)
        {
            if
            (
                isA<inletOutletFvPatchScalarField>
            (
                input[i].boundaryField()[patchi]
            )
            )
            {
                inletSpecies.append(i);
            }
        }
        forAll(mesh.boundary()[patchi], facei)
        {
            forAll(input, i)
            {
                values[i] = input[i].boundaryField()[patchi][facei];
            }
            massFractions(values, weights, massInput);
            forAll(output, i)
            {
                output[i].boundaryFieldRef()[patchi][facei] = values[i];
            }
        }

        // inletOutlet stores its inflow composition separately from value.
        if (inletSpecies.empty())
        {
            continue;
        }
        forAll(mesh.boundary()[patchi], facei)
        {
            forAll(input, i)
            {
                values[i] = input[i].boundaryField()[patchi][facei];
            }
            for (const label i : inletSpecies)
            {
                values[i] = refCast<const inletOutletFvPatchScalarField>
                (
                    input[i].boundaryField()[patchi]
                )
                                .refValue()[facei];
            }
            massFractions(values, weights, massInput);
            for (const label i : inletSpecies)
            {
                refCast<inletOutletFvPatchScalarField>
                (
                    output[i].boundaryFieldRef()[patchi]
                )
                    .refValue()[facei]
                    = values[i];
            }
        }
    }
}

}

void prepareMoleFractionFields(const fvMesh& mesh, const word& phaseName)
{
    const IOdictionary thermo
    (
        IOobject
        (
            IOobject::groupName("thermophysicalProperties", phaseName),
            mesh.time().constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );
    wordList species;
    if (thermo.found("foamChemistryFile"))
    {
        // Match the authoritative species ordering used by foamChemistryReader.
        const dictionary mechanism
        (
            IFstream(thermo.get<fileName>("foamChemistryFile").expand())()
        );
        species = wordList(mechanism.lookup("species"));
    }
    else if (thermo.found("species"))
    {
        species = wordList(thermo.lookup("species"));
    }
    else
    {
        return; // Native pure-phase models have no species fields.
    }
    boolList massInput(species.size(), false);
    bool needsConversion = false;
    forAll(species, i)
    {
        IOobject y
        (
            IOobject::groupName(species[i], phaseName),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        );
        massInput[i] = y.typeHeaderOk<volScalarField>(false);
        if (massInput[i])
        {
            continue;
        }
        if (!y.localFilePath(volScalarField::typeName, false).empty())
        {
            FatalErrorInFunction
                << "Existing mass-fraction file " << y.objectPath()
                << " has an invalid header; it will not be replaced by X input"
                << exit(FatalError);
        }
        IOobject x
        (
            "X." + IOobject::groupName(species[i], phaseName),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        );
        needsConversion
            = needsConversion || x.typeHeaderOk<volScalarField>(false);
    }
    if (!needsConversion)
    {
        return; // Preserve native Ydefault behavior.
    }

    dictionary speciesData(thermo);
    if (thermo.found("foamChemistryThermoFile"))
    {
        speciesData = dictionary
        (
            IFstream(thermo.get<fileName>("foamChemistryThermoFile").expand())()
        );
    }
    scalarField weights(species.size());
    PtrList<volScalarField> input(species.size()), output(species.size());
    forAll(species, i)
    {
        weights[i] = speciesData.subDict(species[i])
                         .subDict("specie")
                         .get<scalar>("molWeight");
        if (weights[i] <= 0)
        {
            FatalIOErrorInFunction(thermo)
                << "Invalid molecular weight for "
                << species[i] << exit(FatalIOError);
        }
        const word yName(IOobject::groupName(species[i], phaseName));
        const word inputName(massInput[i] ? yName : word("X." + yName));
        input.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    inputName,
                    mesh.time().timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE,
                    false
                ),
                mesh
            )
        );
        if (input[i].dimensions() != dimless)
        {
            FatalErrorInFunction << inputName << " must be dimensionless"
                << exit(FatalError);
        }
        input[i].boundaryFieldRef().evaluateCoupled<void>();
        output.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    yName,
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    false
                ),
                input[i]
            )
        );
        if (massInput[i])
        {
            continue;
        }
        checkBoundary(input[i]);
    }
    convertFields(weights, massInput, input, output);
    // Validate the complete composition before writing any new species file.
    // These are solver inputs, independent of the result-write precision.
    const unsigned precision = IOstream::minPrecision(17);
    forAll(output, i)
    {
        if (massInput[i])
        {
            continue;
        }
        if (!output[i].write())
        {
            FatalErrorInFunction << "Cannot write converted Y field "
                << output[i].name() << exit(FatalError);
        }
        Info<< "Converted " << input[i].name() << " to mass-fraction field "
            << output[i].name() << " in region " << mesh.name() << endl;
    }
    IOstream::defaultPrecision(precision);
}
}
