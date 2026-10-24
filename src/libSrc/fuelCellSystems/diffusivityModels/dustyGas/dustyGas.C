/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "dustyGas.H"
#include "dustyGasKernel.H"
#include "fsgDiffusionVolumes.H"
#include "fsgMolecularWeights.H"
#include "volFields.H"
#include "compositionInput.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
namespace diffusivityModels
{
defineTypeNameAndDebug(dustyGas, 0);
addToRunTimeSelectionTable(diffusivityModel, dustyGas, dictionary);

dustyGas::dustyGas
(
    const word& name,
    const fvMesh& mesh,
    scalarField& diff,
    const dictionary& dict
)
:
    diffusivityModel(name, mesh, diff, dict),
    formulation_(dict.lookupOrDefault<word>("formulation", "general")),
    Tname_(dict.lookupOrDefault<word>("Tname", "T")),
    pName_(dict.lookupOrDefault<word>("pName", "p")),
    epsTau_(1),
    diameter_("dPore", dimLength, dict)
{
    const scalar eps = dict.getCheck<scalar>
    (
        "porosity",
        [](scalar value)
        {
            return value > 0 && value <= 1;
        }
    );
    const scalar tau = dict.getCheck<scalar>
    (
        "tortuosity",
        [](scalar value)
        {
            return value >= 1;
        }
    );
    if (formulation_ != "general" && formulation_ != "wilke")
    {
        FatalIOErrorInFunction(dict)
            << "formulation must be general or wilke" << exit(FatalIOError);
    }
    if (diameter_.value() <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "dPore must be positive" << exit(FatalIOError);
    }
    epsTau_ = eps/tau;
    if (coupledFlux() && (Tname_ != "T" || pName_ != "p"))
    {
        FatalIOErrorInFunction(dict)
            << "General DGM uses thermodynamic T and absolute p; use Tname T and pName p"
            << exit(FatalIOError);
    }
    writeData();
}


void dustyGas::writeData()
{
    if (!firstIndex_)
    {
        return;
    }
    Info<< "dustyGas zone " << zoneName_ << ": formulation " << formulation_
        << ", eps/tau " << epsTau_ << ", pore diameter " << diameter_.value()
        << endl;
    firstIndex_ = false;
}


void dustyGas::evaluate()
{
    FatalErrorInFunction
        << "dustyGas requires mixture-level evaluation, not a binary evaluate() call"
        << exit(FatalError);
}


bool dustyGas::correctMixture
(
    const PtrList<volScalarField>& X,
    PtrList<volScalarField>& diffusivity
)
{
    updateMixture(X, diffusivity, -1);
    return true;
}


bool dustyGas::correctMixture
(
    const PtrList<volScalarField>& X,
    PtrList<volScalarField>& diffusivity,
    label i
)
{
    if (i < 0 || i >= X.size())
    {
        FatalErrorInFunction << "Invalid species index " << i
            << exit(FatalError);
    }
    updateMixture(X, diffusivity, i);
    return true;
}


void dustyGas::updateMixture
(
    const PtrList<volScalarField>& X,
    PtrList<volScalarField>& diffusivity,
    label speciesIndex
)
{
    const volScalarField& T = mesh_.lookupObject<volScalarField>(Tname_);
    const volScalarField& p = mesh_.lookupObject<volScalarField>(pName_);
    const label n = X.size();
    scalarField x(n), W(n), volume(n), D;
    const label begin = speciesIndex < 0 ? 0 : speciesIndex;
    const label end = speciesIndex < 0 ? n : speciesIndex + 1;
    forAll(X, k)
    {
        const word species = moleFractionSpecies(X[k].name());
        W[k] = fsgMolecularWeights[species]/1000;
        volume[k] = fsgDiffusionVolumes[species];
    }

    for (const label cell : cells_)
    {
        scalar sum = 0;
        forAll(X, k)
        {
            x[k] = Foam::max(X[k][cell], scalar(0));
            sum += x[k];
        }

        if (sum <= SMALL)
        {
            FatalErrorInFunction << "Invalid mixture fractions"
                << exit(FatalError);
        }
        forAll(X, k)
        {
            x[k] /= sum;
        }

        dustyGasDiffusion::coefficients
        (
            x,
            W,
            volume,
            T[cell],
            p[cell],
            epsTau_,
            diameter_.value(),
            D
        );
        for (label i = begin; i < end; ++i)
        {
            // A scalar splitting coefficient, not the general DGM closure.
            diff_[cell] = D[i];
            diffusivity[i][cell] = D[i];
        }
    }
}
}
}
