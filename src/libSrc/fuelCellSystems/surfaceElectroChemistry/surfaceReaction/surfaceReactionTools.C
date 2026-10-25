/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "surfaceReactionTools.H"
#include "regionType.H"
#include "IOdictionary.H"
#include "regionProperties.H"
#include "mappedPatchBase.H"
#include "phaseModel.H"
#include "rhoReactionThermo.H"

namespace Foam
{
namespace surfaceReaction
{
scalarField concentrationFactor
(
    const phaseModel& phase,
    label patchi,
    const dictionary& electrode
)
{
    scalarField factor(phase.boundaryField()[patchi].size(), scalar(1));
    const dictionary& species = electrode.subOrEmptyDict("species");
    const basicSpecieMixture& mixture
        = refCast<const rhoReactionThermo>(phase.thermo()).composition();
    const tmp<volScalarField> density(phase.rho());
    const scalarField& rho = density().boundaryField()[patchi];
    forAllConstIter
    (
        dictionary,
        species,
        iter
    )
    {
        const dictionary& coefficients = iter().dict();
        const scalar cRef = coefficients.get<scalar>("cRef");
        if (cRef <= 0)
        {
            FatalIOErrorInFunction(coefficients)
                << "cRef must be positive" << exit(FatalIOError);
        }
        const label index = mixture.species()[iter().keyword()];
        factor *= pow
        (
            phase.Y()[index].boundaryField()[patchi]*rho
                /(mixture.W(index)*1e-3*cRef),
            coefficients.get<scalar>("ksi")
        );
    }
    return factor;
}


void checkConformal
(
    const fvPatch& source,
    const mappedPatchBase& mapping,
    const dictionary& dict
)
{
    const fvMesh& target = refCast<const fvMesh>(mapping.sampleMesh());
    const label patchi
        = target.boundaryMesh().findPatchID(mapping.samplePatch());
    scalarField area(source.magSf());
    mapping.reverseDistribute(area, plusEqOp<scalar>());
    const scalarField& targetArea = target.magSf().boundaryField()[patchi];
    vectorField centres(target.Cf().boundaryField()[patchi]);
    mapping.distribute(centres);
    if
    (
        gSum(source.magSf()) <= 0
     || gMax(mag(area - targetArea)/targetArea) > 1e-6
     || gMax(mag(centres - source.Cf() - mapping.offset())) > 1e-8
    )
    {
        FatalIOErrorInFunction(dict)
            << "Surface reactions require translated conformal, one-to-one patches"
            << exit(FatalIOError);
    }
}


//- Sample main-mesh interface temperatures, including processor-cut faces.
Foam::scalarField interfaceTemperature
(
    const Foam::surfaceScalarField& temperature,
    const Foam::regionType& region,
    Foam::label patchi
)
{
    const Foam::polyPatch& patch = region.boundaryMesh()[patchi];
    const Foam::fvMesh& mainMesh = temperature.mesh();
    Foam::scalarField values(patch.size());
    forAll(values, facei)
    {
        const Foam::label mainFace = region.faceMap()[patch.start() + facei];
        if (mainFace < mainMesh.nInternalFaces())
        {
            values[facei] = temperature[mainFace];
        }
        else
        {
            const Foam::label mainPatch
                = mainMesh.boundaryMesh().whichPatch(mainFace);
            values[facei]
                = temperature.boundaryField()
                      [mainPatch]
                      [mainFace - mainMesh.boundaryMesh()[mainPatch].start()];
        }
    }
    return values;
}


//- Read a copy: model settings must outlive this temporary dictionary.
Foam::dictionary
surfaceControl(const Foam::fvMesh& mesh, const Foam::word& cell)
{
    const Foam::IOdictionary regions
    (
        Foam::IOobject
        (
            "regionProperties",
            mesh.time().constant(),
            mesh,
            Foam::IOobject::MUST_READ,
            Foam::IOobject::NO_WRITE,
            false
        )
    );
    const Foam::regionProperties regionGroups(mesh.time());
    if (regionGroups.found("electric") && !regionGroups["electric"].empty())
    {
        FatalIOErrorInFunction(regions)
            << "Surface electrochemistry does not use electric regions"
            << Foam::exit(Foam::FatalIOError);
    }
    return regions.subDict("surfaceControls").subDict(cell);
}

}
}
