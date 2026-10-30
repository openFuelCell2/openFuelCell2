/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "regionTypeList.H"
#include "volFields.H"
#include "IOdictionary.H"
#include "fuelCellSystem.H"
#include "electric.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::regionTypeList::regionTypeList(const fvMesh& mesh)
:
    PtrList<regionType>(),
    mesh_(mesh),
    region_(mesh.time())
{
    reset(region_);

    active(true);
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::regionTypeList::~regionTypeList()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::regionTypeList::active(const bool warn) const
{
    bool a = false;
    forAll(*this, i)
    {
        a = a || this->operator[](i).active();
    }

    if (warn && this->size() && !a)
    {
        Info<< "Cannot find active regions..." << endl;
    }

    return a;
}


void Foam::regionTypeList::reset(const regionProperties& rp)
{
    const IOdictionary parent
    (
        IOobject
        (
            "regionProperties",
            mesh_.time().constant(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );
    const dictionary& controls = parent.subOrEmptyDict("electricControls");
    forAllConstIter
    (
        dictionary,
        controls,
        iter
    )
    {
        if
        (
            !iter().isDict() || !rp.found("electric")
         || !rp["electric"].found(iter().keyword())
        )
        {
            FatalIOErrorInFunction(controls)
                << "electricControls entry " << iter().keyword()
                << " must name a declared electric region"
                << exit(FatalIOError);
        }
    }

    wordList regionNames;

    forAllConstIter
    (
        HashTable<wordList>,
        rp,
        iter
    )
    {
        const wordList& regions = iter();

        forAll(regions, regionI)
        {
            if (!regionNames.found(regions[regionI]))
            {
                regionNames.append(regions[regionI]);
            }
        }
    }

    this->setSize(regionNames.size());

    //- Creating the regions in order:
    //- fluid-->solid-->electric
    //- It is found solving in this order
    //- makes the solution more stable
    //
    wordList modelTypes = { "fluid", "solid", "electric" };

    //- Add other types in needed..
    for (const word& typeI : rp.sortedToc())
    {
        modelTypes.push_uniq(typeI);
    }

    label i = 0;

    for (auto& modelType : modelTypes)
    {
        if (rp.found(modelType))
        {
            for (auto& region : rp[modelType])
            {
                Info<< "Creating " << region << endl;

                this->set(i++, regionType::New(mesh_, region, modelType));
            }
        }
    }
}


void Foam::regionTypeList::correct()
{
    forAll(*this, i)
    {
        this->operator[](i).correct();
    }
}


void Foam::regionTypeList::setRDeltaT()
{
    forAll(*this, i)
    {
        this->operator[](i).setRDeltaT();
    }
}


void Foam::regionTypeList::solve()
{
    forAll(*this, i)
    {
        this->operator[](i).solve();
    }
}


void Foam::regionTypeList::solveElectric()
{
    forAll(*this, i)
    {
        if (this->operator[](i).type() == "electric")
        {
            this->operator[](i).solve();
        }
    }
}


void Foam::regionTypeList::finalizeReactionCurrents()
{
    bool requested = false;
    forAll(*this, i)
    {
        const regionType& region = this->operator[](i);
        if (isA<regionTypes::electric>(region))
        {
            requested = requested
             || refCast<const regionTypes::electric>(region)
                       .reactionResolvedCurrent();
        }
    }
    if (!requested)
    {
        return;
    }

    // The last potential solve changes phi after the reaction models were
    // evaluated. Refresh their actual J fields before current attribution.
    correct();
    forAll(*this, i)
    {
        regionType& region = this->operator[](i);
        if (isA<regionTypes::electric>(region))
        {
            refCast<regionTypes::electric>(region).solveReactionCurrents();
        }
    }
}


void Foam::regionTypeList::mapToCell(fuelCellSystem& fuelCell)
{
    forAll(*this, i)
    {
        this->operator[](i).mapToCell(fuelCell);
    }
}


void Foam::regionTypeList::mapFromCell(fuelCellSystem& fuelCell)
{
    forAll(*this, i)
    {
        this->operator[](i).mapFromCell(fuelCell);
    }
}


// ************************************************************************* //
