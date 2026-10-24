/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "lambdaSigma.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace sigmaModels
{
defineTypeNameAndDebug(lambdaSigma, 0);

addToRunTimeSelectionTable(sigmaModel, lambdaSigma, dictionary);
}
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::sigmaModels::lambdaSigma::lambdaSigma
(
    const fvMesh& mesh,
    const dictionary& sigmaDictionary
)
:
    sigmaModel(mesh, sigmaDictionary),
    lambdaName_(sigmaDictionary_.lookup("lambdaName")),
    TName_(sigmaDictionary_.lookupOrDefault<word>("T", "T")),
    catalyst_(sigmaDictionary_.lookupOrDefault<Switch>("catalyst", false)),
    corr_(sigmaDictionary_.lookupOrDefault<scalar>("corr", 1.0))
{
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::sigmaModels::lambdaSigma::~lambdaSigma()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::sigmaModels::lambdaSigma::correct(volScalarField& sigmaField) const
{
    //     word lambdaName = IOobject::groupName(lambdaName_, mesh_.name());
    const scalarField& lambda = mesh_.lookupObject<volScalarField>(lambdaName_);

    //     word TName = IOobject::groupName(TName_, mesh_.name());
    const scalarField& T = mesh_.lookupObject<volScalarField>(TName_);

    forAll(cellZoneIDs_, zoneI)
    {
        const labelList& cells = mesh_.cellZones()[cellZoneIDs_[zoneI]];

        forAll(cells, i)
        {
            const label cellI = cells[i];
            const scalar w = lambda[cellI];

            if (w >= 1.0)
            {
                sigmaField[cellI] = (0.514*w - 0.326)
                    *exp(1268.*(1./303. - 1./T[cellI]));
            }
            else
            {
                sigmaField[cellI]
                    = 0.1879*w*exp(1268.*(1./303. - 1./T[cellI]));
            }

            sigmaField[cellI] *= corr_;

            if (catalyst_)
            {
                scalar porNaf
                (
                    sigmaDictionary_.lookupOrDefault<scalar>("porNaf", 1.0)
                );
                scalar por
                (
                    sigmaDictionary_.lookupOrDefault<scalar>("porosity", 0.0)
                );

                sigmaField[cellI] *= pow((scalar(1) - por)*porNaf, 1.5);
            }
        }
    }
}


// ************************************************************************* //
