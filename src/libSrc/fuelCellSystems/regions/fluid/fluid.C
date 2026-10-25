/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "fluid.H"
#include "fuelCellSystem.H"
#include "patchToPatchInterpolation.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //
namespace Foam
{
namespace regionTypes
{
defineTypeNameAndDebug(fluid, 0);

addToRunTimeSelectionTable(regionType, fluid, dictionary);
}
}

// * * * * * * * * * * * * * * Private functions * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::regionTypes::fluid::fluid(const fvMesh& mesh, const word& regionName)
:
    regionType(mesh, regionName),

    mesh_(mesh)
{
    //- correct fluid, solve the mass and momentum equations, singlePhase and twoPhase.
    phases_ = phaseSystem::New(*this);
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //
Foam::regionTypes::fluid::~fluid()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
void Foam::regionTypes::fluid::solve()
{
    phases_->solve();
}


void Foam::regionTypes::fluid::setRDeltaT()
{
    phases_->setRDeltaT();
}


void Foam::regionTypes::fluid::correct()
{
    phases_->correctEnergyTransport();
    phases_->correctThermo();
    phases_->correct();
}


void Foam::regionTypes::fluid::mapToCell(fuelCellSystem& fuelCell)
{
    Info<< "Map " << name() << " to Cell" << nl << endl;

    const uniformDimensionedVectorField& g
        = this->time().lookupObject<uniformDimensionedVectorField>("g");

    //- Continuous phase name
    const word& continuous = phases_->continuous();

    // Phase model
    phaseModel& phase = phases_->phases()[continuous];

    if (phase.isothermal())
    {
        return;
    }

    //- Gravity effect heat, alpha*rho*(U&g)
    volScalarField heatSource(phase*phase.thermo().rho()*(phase.U() & g));

    forAll(phases_->phases(), phasei)
    {
        heatSource += phases_->phases()[phasei].Qdot().ref();
    }

    // Heat transfer field in the main mesh.
    volScalarField heatSource0
    (
        IOobject("heatSource", mesh_.time().timeName(), mesh_),
        mesh_,
        dimensionedScalar("zero", dimEnergy/dimVolume/dimTime, 0.0)
    );

    heatSource0.rmap(heatSource, cellMapIO_);

    // Map to the main mesh.
    fuelCell.Qdot() += heatSource0;
    fuelCell.Qdot() += phases_->heatTransfer(fuelCell.T(), cellMapIO_)();

    //- Temperature derivative of the heat source (for source linearization)
    volScalarField dQdotdT
    (
        IOobject("dQdotdT", phase.mesh().time().timeName(), phase.mesh()),
        phase.mesh(),
        dimensionedScalar
        (
            "zero",
            dimEnergy/dimVolume/dimTime/dimTemperature,
            0.0
        )
    );

    forAll(phases_->phases(), phasei)
    {
        dQdotdT += phases_->phases()[phasei].dQdotdT().ref();
    }

    volScalarField dQdotdT0
    (
        IOobject("dQdotdT", mesh_.time().timeName(), mesh_),
        mesh_,
        dimensionedScalar
        (
            "zero",
            dimEnergy/dimVolume/dimTime/dimTemperature,
            0.0
        )
    );

    dQdotdT0.rmap(dQdotdT, cellMapIO_);

    fuelCell.dQdotdT() += dQdotdT0;

    // Rho*Cp
    scalarField rhoCp(phase*phase.thermo().Cp()*phase.thermo().rho());
    fuelCell.rhoCp().rmap(rhoCp, cellMapIO_);

    // contErr*Cp
    scalarField contErrCp(phase.continuityError()*phase.thermo().Cp());

    // Perform reverse mapping
    fuelCell.contErrCp().rmap(contErrCp, cellMapIO_);

    // Map air fluxes
    labelList internalFaceMap(SubList<label>(faceMap_, this->nInternalFaces()));

    scalarField internalFaceMask
    (
        scalarField::subField(faceMask_, this->nInternalFaces())
    );

    //
    // ** recall phi already incorporates rho **
    //
    surfaceScalarField& rhoPhi = phase.alphaRhoPhiRef();

    scalarField rhoCpPhi(linearInterpolate(phase.thermo().Cp())*rhoPhi);

    fuelCell.phi().rmap(rhoPhi*internalFaceMask, internalFaceMap);

    fuelCell.rhoCpPhi().rmap(rhoCpPhi*internalFaceMask, internalFaceMap);

    // Do flux boundary conditions
    forAll(patchesMapIO_, patchI)
    {
        if
        (
            patchesMapIO_[patchI] > -1
         && patchesMapIO_[patchI] < mesh_.boundary().size()
        )
        {
            // Patch maps
            labelField curFpm
            (
                labelField::subField
                (
                    faceMap_,
                    this->boundary()[patchI].size(),
                    this->boundary()[patchI].patch().start()
                )
            );

            scalarField curMask
            (
                scalarField::subField
                (
                    faceMask_,
                    this->boundary()[patchI].size(),
                    this->boundary()[patchI].patch().start()
                )
            );

            curFpm -= mesh_.boundary()[patchesMapIO_[patchI]].patch().start();

            fuelCell.phi()
                .boundaryFieldRef()[patchesMapIO_[patchI]]
                .scalarField::rmap
                (
                    (rhoPhi.boundaryFieldRef()[patchI])*curMask,
                    curFpm
                );

            fuelCell.rhoCpPhi()
                .boundaryFieldRef()[patchesMapIO_[patchI]]
                .scalarField::rmap
                (
                    (phase.thermo().Cp().ref().boundaryFieldRef()[patchI]
                     *rhoPhi.boundaryFieldRef()[patchI])
                        *curMask,
                    curFpm
                );
        }
    }

    //- effective thermal conductivities

    scalarField kF(nCells(), 0.0);

    kF = phase.kappa()*phase;

    forAll(phases_->porousZone(), iz)
    {
        label znId = this->cellZones().findZoneID
        (
            phases_->porousZone()[iz].zoneName()
        );

        scalar CpZn, kZn;
        phases_->porousZone()[iz].dict().lookup("Cp") >> CpZn;
        phases_->porousZone()[iz].dict().lookup("k") >> kZn;

        scalar porZn = phases_->porousZone()[iz].porosity();

        labelList znCells(this->cellZones()[znId]);

        forAll(znCells, cellI)
        {
            label cellId = znCells[cellI];

            kF[cellId] = kZn*(scalar(1) - porZn) + kF[cellId]*porZn;
        }
    }

    // Perform reverse mapping
    fuelCell.k().rmap(kF, cellMapIO_);
}


void Foam::regionTypes::fluid::mapFromCell(fuelCellSystem& fuelCell)
{
    Info<< "Map " << name() << " from Cell" << nl << endl;

    const word& continuous = phases_->continuous();

    phaseModel& phase = phases_->phases()[continuous];

    if (phase.isothermal())
    {
        return;
    }

    volScalarField& he = phase.thermoRef().he();
    volScalarField& p = phase.thermoRef().p();

    volScalarField& T = phase.thermoRef().T();

    forAll(phase.thermo().T(), cellI)
    {
        T[cellI] = fuelCell.T()[cellMapIO_[cellI]];
    }

    T.correctBoundaryConditions();
    he = phase.thermoRef().he(p, T).ref();

    he.correctBoundaryConditions();
}


// ************************************************************************* //
