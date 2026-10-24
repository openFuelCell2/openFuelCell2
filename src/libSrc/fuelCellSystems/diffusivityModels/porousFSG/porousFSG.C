/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "porousFSG.H"
#include "addToRunTimeSelectionTable.H"

#include "labelList.H"
#include "volFields.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace diffusivityModels
{
defineTypeNameAndDebug(porousFSG, 0);
addToRunTimeSelectionTable(diffusivityModel, porousFSG, dictionary);
}
}

// Standard atmosphere pressure [Pa]
// BIPM 10th Conferance Generale des Poids et Mesures (resolution 4)
const Foam::dimensionedScalar pAtm("pAtm", Foam::dimPressure, 1.01325e5);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::diffusivityModels::porousFSG::porousFSG
(
    const word& name,
    const fvMesh& mesh,
    scalarField& diff,
    const dictionary& dict
)
:
    diffusivityModel(name, mesh, diff, dict),
    Tname_(dict_.lookup("Tname")),
    pName_(dict_.lookup("pName")),
    alphaName_(dict_.lookup("alphaName")),
    spA_(dict_.lookupOrDefault<word>("speciesA", word::null)),
    mA_(0),
    vA_(0),
    spB_(dict_.lookupOrDefault<word>("speciesB", word::null)),
    mB_(0),
    vB_(0),
    eps_(1),
    tau_(1),
    dPore_(dict_.get<dimensionedScalar>("dPore"))
{
    // The mixture driver supplies each actual pair before evaluation.
    // Explicit pairs remain optional for direct/standalone callers.
    if (spA_.empty() != spB_.empty())
    {
        FatalIOErrorInFunction(dict_)
            << "Provide both speciesA/speciesB or neither"
            << exit(FatalIOError);
    }
    if (!spA_.empty())
    {
        setSpecies(spA_, spB_);
    }
    // porosity
    if (dict_.readIfPresent("porosity", eps_))
    {
        if (eps_ <= 0.0 || eps_ > 1.0)
        {
            FatalIOErrorIn
            (
                "Foam::porousFSG::porousFSG"
                "(const fvMesh&, const scalarField&, const labelList&, "
                "const dictionary&)",
                dict_
            ) << "out-of-range porosity value "
                << eps_ << exit(FatalIOError);
        }
    }

    // tortuosity
    if (dict_.readIfPresent("tortuosity", tau_))
    {
        if (tau_ < 1.0)
        {
            FatalIOErrorIn
            (
                "Foam::porousFSG::porousFSG"
                "(const fvMesh&, const scalarField&, const labelList&, "
                "const dictionary&)",
                dict_
            ) << "out-of-range tortuosity value "
                << tau_ << exit(FatalIOError);
        }
    }
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::diffusivityModels::porousFSG::setSpecies(word spA, word spB)
{
    for (const word& species : wordList({ spA, spB }))
    {
        if
        (
            !fsgMolecularWeights.found(species)
         || !fsgDiffusionVolumes.found(species)
        )
        {
            FatalErrorInFunction << "Unknown FSG species " << species
                << exit(FatalError);
        }
        if
        (
            fsgMolecularWeights(species) <= 0
         || fsgDiffusionVolumes(species) <= 0
        )
        {
            FatalErrorInFunction << "Non-positive Fuller data for " << species
                << exit(FatalError);
        }
    }
    spA_ = spA;
    spB_ = spB;

    mA_ = fsgMolecularWeights(spA_);
    vA_ = fsgDiffusionVolumes(spA_);

    mB_ = fsgMolecularWeights(spB_);
    vB_ = fsgDiffusionVolumes(spB_);
}


void Foam::diffusivityModels::porousFSG::writeData()
{
    if (firstIndex_)
    {
        Info<< "diffusivityModels::porousFSG:" << nl;
        Info<< "    diffusing speciesA molWt diffVol:  " << spA_ << " " << mA_
            << " " << vA_ << nl;
        Info<< "    background speciesB molWt diffVol: " << spB_ << " " << mB_
            << " " << vB_ << nl;
        Info<< "    dPore      = " << dPore_ << nl
            << "    porosity   = " << eps_ << nl << "    tortuosity = " << tau_
            << endl;

        firstIndex_ = false;
    }
}


void Foam::diffusivityModels::porousFSG::evaluate()
{
    if (spA_.empty() || spB_.empty())
    {
        FatalErrorInFunction << "Set a species pair before evaluating porousFSG"
            << exit(FatalError);
    }
    // Molecular diffusion is always part of the porous resistance.
    binaryFSG bfsg
    (
        zoneName_,
        mesh_,
        diff_,
        Tname_,
        pName_,
        spA_,
        spB_
    );
    bfsg.evaluate();

    // knudsen
    // -------
    scalarField diffK(diff_);
    dimensionedScalar MW("MW", dimensionSet(1, 0, 0, 0, -1, 0, 0), mA_);

    knudsen knud = knudsen
    (
        this->zoneName_,
        this->mesh_,
        diffK,
        this->Tname_,
        this->dPore_,
        MW
    );
    knud.evaluate();

    //- alpha value
    const volScalarField& alpha
        = this->mesh_.lookupObject<volScalarField>(alphaName_);

    // combine as (eps/tau)*harmonicMean
    // -------
    forAll(cells_, i)
    {
        diff_[cells_[i]] = Foam::pow(alpha[cells_[i]], 1.5)*eps_/tau_
            /(1/diff_[cells_[i]] + 1/diffK[cells_[i]]);
    }
}


// ************************************************************************* //
