/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "diffusivityModelList.H"
#include "volFields.H"
#include "IOdictionary.H"
#include "compositionInput.H"

// * * * * * * * * * * * * * * * * Static data  * * * * * * * * * * * * * * //

const Foam::word Foam::diffusivityModelList::dictName("diffusivityModel");

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::diffusivityModelList::diffusivityModelList
(
    const fvMesh& mesh,
    word phaseName
)
:
    diffusivityModelList
    (
        mesh,
        IOdictionary
        (
            IOobject
            (
                IOobject::groupName(dictName, phaseName),
                mesh.time().constant(),
                mesh,
                IOobject::MUST_READ_IF_MODIFIED,
                IOobject::NO_WRITE
            )
        ),
        phaseName
    )
{
}


Foam::diffusivityModelList::diffusivityModelList
(
    const fvMesh& mesh,
    const dictionary& dict,
    word phaseName
)
:
    PtrList<diffusivityModel>(),
    mesh_(mesh),
    diff_(mesh.nCells(), 0.0)
{
    reset(dict);

    active();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::diffusivityModelList::~diffusivityModelList()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::diffusivityModelList::active() const
{
    if (!this->size())
    {
        Info<< "No diffusivity models active" << endl;
    }

    return this->size();
}


void Foam::diffusivityModelList::reset(const dictionary& dict)
{
    label count = 0;
    forAllConstIter
    (
        dictionary,
        dict,
        iter
    )
    {
        if (iter().isDict())
        {
            count++;
        }
    }

    this->setSize(count);
    label i = 0;
    forAllConstIter
    (
        dictionary,
        dict,
        iter
    )
    {
        if (iter().isDict())
        {
            const word& name = iter().keyword();
            const dictionary& modelDict = iter().dict();

            this->set
            (
                i++,
                diffusivityModel::New(name, mesh_, diff_, modelDict)
            );
        }
    }
    labelList dustyOwner(mesh_.nCells(), -1);
    forAll(*this, j)
    {
        if (this->operator[](j).type() != "dustyGas")
        {
            continue;
        }
        for (const label cell : this->operator[](j).cells())
        {
            if (dustyOwner[cell] >= 0)
            {
                FatalIOErrorInFunction(dict)
                    << "Overlapping dustyGas zone entries"
                    << exit(FatalIOError);
            }
            dustyOwner[cell] = j;
        }
    }
    coupled_.reset(new dustyGasTransport(mesh_, *this));
}


void Foam::diffusivityModelList::correct
(
    const PtrList<volScalarField>& X,
    PtrList<volScalarField>& diffSp,
    label inertIndex
)
{
    // Zone-first dispatch lets DGM assemble one state for every species.
    // Legacy models keep their existing one-species/binary evaluation path.
    forAll(*this, j)
    {
        diffusivityModel& model = this->operator[](j);
        if (model.correctMixture(X, diffSp))
        {
            continue;
        }
        forAll(X, i)
        {
            if (i == inertIndex || model.correctMixture(X, diffSp, i))
            {
                continue;
            }
            if (model.isFixed())
            {
                model.evaluate();
                model.writeData();
                for (const label cell : model.cells())
                {
                    diffSp[i][cell] = model.diff()[cell];
                }
                continue;
            }
            if (!model.isBinary())
            {
                FatalErrorInFunction
                    << "Model must supply mixture, fixed or binary diffusivity"
                    << exit(FatalError);
            }
            // Species diffusivity from the pairwise binary coefficients:
            // D_i = (1 - X_i)/sum(l != i, X_l/D_il).
            scalarField sum(diffSp[i].size(), 0);

            forAll(X, l)
            {
                if (l == i)
                {
                    continue;
                }
                model.setSpecies
                (
                    moleFractionSpecies(X[i].name()),
                    moleFractionSpecies(X[l].name())
                );
                model.evaluate();
                model.writeData();

                for (const label k : model.cells())
                {
                    if (model.diff()[k] != 0)
                    {
                        sum[k] += X[l][k]/model.diff()[k];
                    }
                }
            }

            for (const label k : model.cells())
            {
                if (sum[k] != 0)
                {
                    diffSp[i][k] = (1 - X[i][k])/sum[k];
                }
            }
        }
    }
    // Correct boundaries only after every zone has supplied its coefficients.
    forAll(X, i)
    {
        if (i != inertIndex)
        {
            diffSp[i].correctBoundaryConditions();
        }
    }
}


// ************************************************************************* //
