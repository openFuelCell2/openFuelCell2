/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "porousSigma.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace sigmaModels
{
defineTypeNameAndDebug(porousSigma, 0);

addToRunTimeSelectionTable(sigmaModel, porousSigma, dictionary);
}
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::sigmaModels::porousSigma::porousSigma
(
    const fvMesh& mesh,
    const dictionary& sigmaDictionary
)
:
    sigmaModel(mesh, sigmaDictionary),
    catalyst_(sigmaDictionary_.lookupOrDefault<bool>("catalyst", false))
{
    sigmaDictionary_.lookup("porosity") >> porosity_;
    sigmaDictionary_.lookup("sigma") >> sigma_;
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::sigmaModels::porousSigma::~porousSigma()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::sigmaModels::porousSigma::correct(volScalarField& sigmaField) const
{
    forAll(cellZoneIDs_, zoneI)
    {
        const labelList& cells = mesh_.cellZones()[cellZoneIDs_[zoneI]];

        forAll(cells, i)
        {
            const label cellI = cells[i];

            sigmaField[cellI] = sigma_*(1.0 - porosity_);

            if (catalyst_)
            {
                scalar porNaf
                (
                    sigmaDictionary_.lookupOrDefault<scalar>("porNaf", 1.0)
                );

                sigmaField[cellI]
                    = sigma_*pow((scalar(1) - porosity_)*porNaf, 1.5);
            }
        }
    }
}


// ************************************************************************* //
