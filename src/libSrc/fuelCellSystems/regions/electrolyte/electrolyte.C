/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "electrolyte.H"
#include "fuelCellSystem.H"
#include "fvCFD.H"
#include "constants.H"
#include "globalIndex.H"

namespace Foam
{
namespace regionTypes
{
defineTypeNameAndDebug(electrolyte, 0);
}
}

Foam::regionTypes::electrolyte::electrolyte
(
    const fvMesh& mesh,
    const word& name
)
:
    regionType(mesh, name),
    phi_
    (
        IOobject
        (
            "phi",
            time().timeName(),
            *this,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        *this
    ),
    T_
    (
        IOobject
        (
            "T",
            time().timeName(),
            *this,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        *this
    ),
    epsilon_
    (
        IOobject("epsilon", time().timeName(), *this),
        *this,
        dimensionedScalar(dimless, 0),
        "zeroGradient"
    ),
    transportFactor_
    (
        IOobject("transportFactor", time().timeName(), *this),
        *this,
        dimensionedScalar(dimless, 0),
        "zeroGradient"
    ),
    currentPhi_
    (
        IOobject
        (
            "iPhi",
            time().timeName(),
            *this,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        *this,
        dimensionedScalar(dimCurrent, 0)
    ),
    j_
    (
        IOobject
        (
            "J",
            time().timeName(),
            *this,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        *this,
        dimensionedScalar(dimCurrent/dimVolume, 0),
        "zeroGradient"
    ),
    jPrime_
    (
        IOobject("jPrime", time().timeName(), *this),
        *this,
        dimensionedScalar(j_.dimensions()/phi_.dimensions(), 0),
        "zeroGradient"
    ),
    jSource_
    (
        IOobject("jSource", time().timeName(), *this),
        *this,
        dimensionedScalar(j_.dimensions(), 0),
        "zeroGradient"
    ),
    transportError_(GREAT),
    referenceCell_(-1)
{
    const dictionary& zones = dict_.subDict("zones");
    labelList assigned(nCells(), 0);
    forAllConstIter
    (
        dictionary,
        zones,
        iter
    )
    {
        const dictionary& zone = iter().dict();
        const label zoneID = cellZones().findZoneID(iter().keyword());
        const scalar porosity = zone.get<scalar>("porosity");
        const scalar bruggeman = zone.get<scalar>("bruggeman");
        if (zoneID < 0 || porosity <= 0 || porosity > 1)
        {
            FatalIOErrorInFunction(zone)
                << "Require an existing cellZone and 0 < porosity <= 1"
                << exit(FatalIOError);
        }
        const scalar factor = Foam::pow(porosity, bruggeman);
        for (const label celli : cellZones()[zoneID])
        {
            ++assigned[celli];
            epsilon_[celli] = porosity;
            transportFactor_[celli] = factor;
        }
    }
    if (gMin(assigned) != 1 || gMax(assigned) != 1)
    {
        FatalIOErrorInFunction(zones)
            << "Electrolyte zones must cover every cell exactly once"
            << exit(FatalIOError);
    }
    epsilon_.correctBoundaryConditions();
    transportFactor_.correctBoundaryConditions();
    setFluxRequired(phi_.name());
    const globalIndex cells(nCells());
    referenceCell_ = cells.isLocal(0) ? cells.toLocal(0) : -1;
}


void Foam::regionTypes::electrolyte::correct()
{
}


void Foam::regionTypes::electrolyte::setRDeltaT()
{
}


Foam::scalar
Foam::regionTypes::electrolyte::chargeError(const scalar scale) const
{
    const volScalarField residual(fvc::div(currentPhi_) - j_);
    return gMax(mag(residual.primitiveField()))*gSum(V())/scale;
}


void Foam::regionTypes::electrolyte::mapToCell(fuelCellSystem&)
{
}


void Foam::regionTypes::electrolyte::mapFromCell(fuelCellSystem& cell)
{
    forAll(T_, celli)
    {
        T_[celli] = cell.T()[cellMapIO_[celli]];
    }
    T_.correctBoundaryConditions();
}


// ************************************************************************* //
