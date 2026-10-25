/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "electric.H"
#include "IOdictionary.H"
#include "zeroGradientFvPatchFields.H"
#include "addToRunTimeSelectionTable.H"

#include "sigmaModelList.H"
#include "dissolvedModel.H"
#include "activationOverpotentialModel.H"

#include "fuelCellSystem.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace regionTypes
{
defineTypeNameAndDebug(electric, 0);

addToRunTimeSelectionTable(regionType, electric, dictionary);
}
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::regionTypes::electric::electric
(
    const fvMesh& mesh,
    const word& regionName
)
:
    regionType(mesh, regionName),

    mesh_(mesh),
    i_
    (
        IOobject
        (
            "i",
            this->time().timeName(),
            *this,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        *this,
        dimensionedVector(dimCurrent/dimArea, Zero),
        zeroGradientFvPatchVectorField::typeName
    ),
    phi_
    (
        IOobject
        (
            activationOverpotentialModel::phiName,
            this->time().timeName(),
            *this,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        *this
    ),
    j_
    (
        IOobject
        (
            activationOverpotentialModel::jName,
            this->time().timeName(),
            *this,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        *this,
        dimensionedScalar(dimCurrent/dimVol, Zero),
        zeroGradientFvPatchScalarField::typeName
    ),
    jPrime_
    (
        IOobject
        (
            "jPrime",
            this->time().timeName(),
            *this,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        *this,
        dimensionedScalar(j_.dimensions()/phi_.dimensions(), Zero),
        zeroGradientFvPatchScalarField::typeName
    ),
    jSource_
    (
        IOobject
        (
            "jSource",
            this->time().timeName(),
            *this,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        *this,
        dimensionedScalar(j_.dimensions(), Zero),
        zeroGradientFvPatchScalarField::typeName
    ),
    reactionResolvedCurrent_
    (
        dict_.lookupOrDefault<Switch>("reactionResolvedCurrent", false)
    ),
    reactionCurrentNames_(),
    reactionCurrents_(),
    unassignedCurrent_(nullptr),
    sigmaField_
    (
        IOobject
        (
            "sigma",
            this->time().timeName(),
            *this,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        *this,
        dimensionedScalar(j_.dimensions()/phi_.dimensions()*dimArea, 1.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    T_
    (
        IOobject
        (
            "T",
            this->time().timeName(),
            *this,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        *this,
        dimensionedScalar
        (
            dimTemperature,
            dict_.getOrDefault<scalar>("T0", 293.15)
        ),
        zeroGradientFvPatchScalarField::typeName
    ),
    control_(false),
    dissolveOnOff_(dict_.lookupOrDefault<Switch>("dissolveOnOff", false)),
    patchName_(word::null),
    zoneName_(word::null),
    cellZoneIDs_(),
    galvanostatic_(true),
    ibar_(nullptr),
    voltage_(nullptr),
    maxPhiStep_(0.2)
{
    setFluxRequired(phi_.name());

    const IOdictionary parent
    (
        IOobject
        (
            "regionProperties",
            mesh.time().constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );
    const dictionary& controls = parent.subOrEmptyDict("electricControls");
    control_ = controls.found(regionName);

    if (dissolveOnOff_)
    {
        dissolved_ = dissolvedModel::New(*this, dict_.subDict("dissolved"));
    }

    sigma_.reset(new sigmaModelList(*this, dict_.subDict("sigma")));

    if (control_)
    {
        const dictionary& controlDict = controls.subDict(regionName);
        patchName_ = controlDict.get<word>("patchName");
        const word mode(controlDict.get<word>("mode"));
        if (mode != "galvanostatic" && mode != "potentiostatic")
        {
            FatalIOErrorInFunction(controlDict)
                << "Unknown electric control mode " << mode
                << "; use galvanostatic or potentiostatic"
                << exit(FatalIOError);
        }
        galvanostatic_ = (mode == "galvanostatic");

        if (galvanostatic_)
        {
            ibar_.reset(Function1<scalar>::New("ibar", controlDict, this));
            maxPhiStep_
                = controlDict.lookupOrDefault<scalar>("maxPhiStep", 0.2);

            if (maxPhiStep_ <= 0)
            {
                FatalIOErrorInFunction(controlDict)
                    << "maxPhiStep must be greater than zero"
                    << exit(FatalIOError);
            }
        }
        else
        {
            voltage_.reset
            (
                Function1<scalar>::New("voltage", controlDict, this)
            );
        }

        if (controlDict.found("zoneName"))
        {
            zoneName_ = controlDict.get<word>("zoneName");
            cellZoneIDs_ = this->cellZones().indices(zoneName_);
            if (cellZoneIDs_.empty())
            {
                FatalIOErrorInFunction(controlDict)
                    << "No cellZones match " << zoneName_ << exit(FatalIOError);
            }
        }
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::regionTypes::electric::~electric()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::regionTypes::electric::solvePotential()
{
    tmp<fvScalarMatrix> phiEqn
    (
        -fvm::laplacian(sigmaField_, phi_, "laplacian(sigma,phi)")
            + fvm::Sp(jPrime_, phi_)
        == jSource_
    );

    // A single reference is sufficient.  The positive Newton diagonal
    // normally removes the Laplacian null space in reacting regions.
    if (phi_.needReference() && nCells())
    {
        phiEqn->setReference(0, phi_[0], true);
    }

    phiEqn->solve();
}


void Foam::regionTypes::electric::solveReactionCurrents()
{
    if (!reactionResolvedCurrent_)
    {
        return;
    }

    wordList names;
    for (const word& fieldName : sortedNames<volScalarField>())
    {
        if (fieldName.find("J.") == 0)
        {
            names.append(fieldName.substr(2));
        }
    }
    if (names.empty())
    {
        return;
    }

    setFluxRequired("phiBoundaryResponse");
    setFluxRequired("phiReactionResponse");

    if (reactionCurrents_.empty())
    {
        reactionCurrentNames_ = names;
        reactionCurrents_.setSize(names.size());
        forAll(names, r)
        {
            reactionCurrents_.set
            (
                r,
                new volVectorField
                (
                    IOobject
                    (
                        IOobject::groupName("i", names[r]),
                        time().timeName(),
                        *this,
                        IOobject::NO_READ,
                        IOobject::AUTO_WRITE
                    ),
                    *this,
                    dimensionedVector("zero", i_.dimensions(), Zero),
                    zeroGradientFvPatchVectorField::typeName
                )
            );
        }
        unassignedCurrent_.reset
        (
            new volVectorField
            (
                IOobject
                (
                    "i.unassigned",
                    time().timeName(),
                    *this,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                *this,
                dimensionedVector("zero", i_.dimensions(), Zero),
                zeroGradientFvPatchVectorField::typeName
            )
        );
    }
    else if (reactionCurrentNames_ != names)
    {
        FatalErrorInFunction
            << "The set of electrochemical reactions changed during the run"
            << exit(FatalError);
    }

    // Resolve each actual reaction source through the common conductivity.
    // Subtract the boundary-only response to avoid assigning imposed
    // collector current to an arbitrary reaction.
    volScalarField boundaryResponse
    (
        IOobject
        (
            "phiBoundaryResponse",
            time().timeName(),
            *this,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        ),
        phi_
    );
    boundaryResponse.primitiveFieldRef() = scalar(0);
    boundaryResponse.correctBoundaryConditions();
    fvScalarMatrix boundaryEqn
    (
        -fvm::laplacian(sigmaField_, boundaryResponse, "laplacian(sigma,phi)")
    );
    if (boundaryResponse.needReference() && nCells())
    {
        boundaryEqn.setReference(0, 0, true);
    }
    boundaryEqn.solve(this->solver(phi_.name()));

    unassignedCurrent_() = i_;
    forAll(names, r)
    {
        const word sourceName(IOobject::groupName("J", names[r]));
        volScalarField response
        (
            IOobject
            (
                "phiReactionResponse",
                time().timeName(),
                *this,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            ),
            phi_
        );
        response.primitiveFieldRef() = scalar(0);
        response.correctBoundaryConditions();
        volScalarField source
        (
            IOobject
            (
                "reactionCurrentSource",
                time().timeName(),
                *this,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            ),
            lookupObject<volScalarField>(sourceName)
        );
        const scalar integratedReactionCurrent
            = gSum(source.primitiveField()*V());
        Info<< "Reaction current " << names[r] << " in " << name() << " = "
            << integratedReactionCurrent << " A" << endl;
        if (response.needReference())
        {
            // A closed conductor requires zero net source. Remove each
            // pathway's uniform imbalance; i.unassigned retains the part
            // that cannot be routed under this boundary convention.
            source -= dimensionedScalar
            (
                "meanReactionSource",
                source.dimensions(),
                integratedReactionCurrent/gSum(V())
            );
        }
        fvScalarMatrix responseEqn
        (
            -fvm::laplacian(sigmaField_, response, "laplacian(sigma,phi)")
            == source
        );
        if (response.needReference() && nCells())
        {
            responseEqn.setReference(0, 0, true);
        }
        responseEqn.solve(this->solver(phi_.name()));

        reactionCurrents_[r]
            = fvc::reconstruct(responseEqn.flux() - boundaryEqn.flux());
        reactionCurrents_[r].correctBoundaryConditions();
        unassignedCurrent_() -= reactionCurrents_[r];
    }
    unassignedCurrent_().correctBoundaryConditions();
}


Foam::scalar Foam::regionTypes::electric::integratedCurrent() const
{
    const scalarField source
    (
        jSource_.primitiveField()
        - jPrime_.primitiveField()*phi_.primitiveField()
    );

    scalar current = 0;

    if (cellZoneIDs_.size())
    {
        forAll(cellZoneIDs_, zoneI)
        {
            const labelList& cells = cellZones()[cellZoneIDs_[zoneI]];

            forAll(cells, i)
            {
                const label cellI = cells[i];
                current += source[cellI]*V()[cellI];
            }
        }
        reduce(current, sumOp<scalar>());
    }
    else
    {
        current = Foam::gSum(source*V());
    }

    return current;
}


void Foam::regionTypes::electric::solve()
{
    Info<< "\nSolve for region " << name() << ":\n" << endl;

    if (control_ && galvanostatic_)
    {
        const label patchID = boundaryMesh().findPatchID(patchName_);

        if (patchID == -1)
        {
            FatalErrorInFunction << "Cannot find " << patchName_
                << "; please check patchName"
                << exit(FatalError);
        }

        const scalar area = Foam::gSum(magSf().boundaryField()[patchID]);
        const scalar oldPhi = Foam::gAverage(phi_.boundaryField()[patchID]);

        // The Newton-linearized equation is affine in the controlled
        // boundary value.  Two unit-response solves therefore give the
        // boundary potential required for the prescribed total current.
        phi_.boundaryFieldRef()[patchID] == scalar(0);
        solvePotential();
        const scalar current0 = integratedCurrent();
        const scalarField phi0(phi_.primitiveField());

        phi_.boundaryFieldRef()[patchID] == scalar(1);
        solvePotential();
        const scalar current1 = integratedCurrent();
        const scalarField phi1(phi_.primitiveField());

        const scalar conductance = current1 - current0;
        const scalar targetCurrent = ibar_->value(time().value())*area;
        scalar targetPhi = oldPhi;

        if (mag(conductance) > VSMALL)
        {
            targetPhi = (targetCurrent - current0)/conductance;
        }
        else
        {
            WarningInFunction
                << "The galvanostatic unit response is too small in region "
                << name() << "; retaining boundary potential " << oldPhi
                << endl;
        }

        const scalar deltaPhi = Foam::max
        (
            -maxPhiStep_,
            Foam::min(maxPhiStep_, targetPhi - oldPhi)
        );
        const scalar boundaryPhi = oldPhi + deltaPhi;

        phi_.primitiveFieldRef() = phi0 + boundaryPhi*(phi1 - phi0);
        phi_.boundaryFieldRef()[patchID] == boundaryPhi;
        phi_.correctBoundaryConditions();

        const scalar current = current0 + boundaryPhi*conductance;
        Info<< "ibar: " << current/area << '\t' << "voltage: " << boundaryPhi
            << endl;
    }
    else
    {
        solvePotential();

        if (control_)
        {
            const label patchID = boundaryMesh().findPatchID(patchName_);
            const scalar area = Foam::gSum(magSf().boundaryField()[patchID]);
            Info<< "ibar: " << integratedCurrent()/area << '\t'
                << "voltage: " << Foam::gAverage(phi_.boundaryField()[patchID])
                << endl;
        }
    }

    // Use the same face conductivity and corrections as the potential equation.
    fvScalarMatrix currentEqn
    (
        -fvm::laplacian(sigmaField_, phi_, "laplacian(sigma,phi)")
    );
    i_ = fvc::reconstruct(currentEqn.flux());
    i_.correctBoundaryConditions();

    if (dissolved_.valid())
    {
        dissolved_->solve();
    }
}


void Foam::regionTypes::electric::setRDeltaT()
{
    //- Do nothing, add if necessary.
}


void Foam::regionTypes::electric::correct()
{
    sigma_->correct(sigmaField_);
    sigmaField_.correctBoundaryConditions();

    // Models that do not provide a Jacobian retain the original explicit
    // source treatment.
    if (Foam::gMax(jPrime_.primitiveField()) <= VSMALL)
    {
        jSource_ = j_;
    }

    if (control_ && !galvanostatic_)
    {
        const label patchID = boundaryMesh().findPatchID(patchName_);

        if (patchID == -1)
        {
            FatalErrorInFunction << "Cannot find " << patchName_
                << "; please check patchName"
                << exit(FatalError);
        }

        phi_.boundaryFieldRef()[patchID] == voltage_->value(time().value());
    }

    if (dissolved_.valid())
    {
        dissolved_->correct();
    }
}


void Foam::regionTypes::electric::mapToCell(fuelCellSystem& fuelCell)
{
    Info<< "Map " << name() << " to Cell " << nl << endl;

    //- heat source
    volScalarField heatSource = (i_ & i_)/sigmaField_;
    volScalarField heatSource0
    (
        IOobject("heatSource", mesh_.time().timeName(), mesh_),
        mesh_,
        dimensionedScalar(dimEnergy/dimVolume/dimTime, Zero)
    );

    heatSource0.rmap(heatSource, cellMapIO_);

    fuelCell.Qdot() += heatSource0;
}


void Foam::regionTypes::electric::mapFromCell(fuelCellSystem& fuelCell)
{
    Info<< "Map " << name() << " from Cell " << nl << endl;

    scalarField& T = T_;

    forAll(T, cellI)
    {
        T[cellI] = fuelCell.T()[cellMapIO_[cellI]];
    }

    T_.correctBoundaryConditions();
}


// ************************************************************************* //
