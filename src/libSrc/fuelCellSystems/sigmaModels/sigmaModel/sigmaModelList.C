/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "sigmaModelList.H"
#include "volFields.H"
#include "IOdictionary.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::sigmaModelList::sigmaModelList(const fvMesh& mesh)
:
    PtrList<sigmaModel>(),
    mesh_(mesh),
    dict_
    (
        IOdictionary
        (
            IOobject
            (
                "sigmaModels",
                mesh.time().constant(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    )
{
    reset(dict_);

    active(true);
}


Foam::sigmaModelList::sigmaModelList(const fvMesh& mesh, const dictionary& dict)
:
    PtrList<sigmaModel>(),
    mesh_(mesh),
    dict_(dict)
{
    reset(dict_);

    active(true);
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::sigmaModelList::~sigmaModelList()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::sigmaModelList::active(const bool warn) const
{
    bool a = false;
    forAll(*this, i)
    {
        a = a || this->operator[](i).active();
    }

    if (warn && this->size() && !a)
    {
        Info<< "No porosity models active" << endl;
    }

    return a;
}


void Foam::sigmaModelList::reset(const dictionary& dict)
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
            //             const word& name = iter().keyword();
            const dictionary& modelDict = iter().dict();

            this->set(i++, sigmaModel::New(mesh_, modelDict));
        }
    }
}


void Foam::sigmaModelList::correct(volScalarField& sigmaField)
{
    forAll(*this, i)
    {
        this->operator[](i).correct(sigmaField);
    }
}


// ************************************************************************* //
