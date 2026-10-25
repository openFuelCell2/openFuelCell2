/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "surfaceElectroChemicalModel.H"
#include "surfaceReactionCurrent.H"
#include "surfaceReactionMassFractionFvPatchScalarField.H"
#include "surfaceReactionVelocityFvPatchVectorField.H"
#include "regionType.H"
#include "phaseSystem.H"
#include "rhoReactionThermo.H"
#include "fuelCellSystem.H"
#include "constants.H"
#include "regionProperties.H"
#include "surfaceInterpolate.H"
#include "surfaceReactionTools.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
defineTypeNameAndDebug(surfaceElectroChemicalModel, 0);
addToRunTimeSelectionTable
(
    surfaceReactionModel,
    surfaceElectroChemicalModel,
    mesh
);
}

Foam::surfaceElectroChemicalModel::surfaceElectroChemicalModel
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    surfaceReactionModel(dict),
    mesh_(mesh),
    control_(surfaceReaction::surfaceControl(mesh, get<word>("cell"))),
    j0_(2),
    asr_(Function1<scalar>::New("ASR", *this)),
    target_
    (
        Function1<scalar>::New
        (
            control_.get<word>("mode") == "galvanostatic" ? "ibar"
                                                            : "voltage",
            control_
        )
    ),
    heatRegion_(nullptr),
    heatPatch_(-1),
    totalMassFlux_(2),
    currentDensity_
    (
        IOobject
        (
            "surfaceCurrent",
            mesh.time().timeName(),
            mesh.time().lookupObject<fvMesh>
            (
                subDict("anode").get<word>("region")
            ),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh.time().lookupObject<fvMesh>
        (
            subDict("anode").get<word>("region")
        ),
        dimensionedScalar(dimCurrent/dimArea, Zero)
    ),
    equilibriumVoltage_
    (
        IOobject
        (
            "surfaceNernst",
            mesh.time().timeName(),
            currentDensity_.mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        currentDensity_.mesh(),
        dimensionedScalar(dimPower/dimCurrent, Zero)
    ),
    heat_
    (
        IOobject
        (
            "surfaceReactionHeat",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimPower/dimVolume, Zero)
    ),
    state_
    (
        IOobject
        (
            "surfaceReactionState",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        )
    ),
    electrons_(get<scalar>("electrons")),
    voltageTolerance_(getOrDefault<scalar>("voltageTolerance", 1e-10)),
    currentTolerance_(getOrDefault<scalar>("currentTolerance", 1e-6)),
    maxIter_(getOrDefault<label>("maxIter", 80))
{
    if
    (
        electrons_ <= 0 || voltageTolerance_ <= 0 || currentTolerance_ <= 0
     || maxIter_ < 1
    )
    {
        FatalIOErrorInFunction(*this)
            << "Positive electrons, tolerances and maxIter are required"
            << exit(FatalIOError);
    }
    const word mode(control_.get<word>("mode"));
    if (mode != "galvanostatic" && mode != "potentiostatic")
    {
        FatalIOErrorInFunction(control_)
            << "Use galvanostatic or potentiostatic" << exit(FatalIOError);
    }

    const wordList electrodes({ "anode", "cathode" });
    scalar massBalance = 0;
    scalar massScale = 0;
    forAll(electrodes, side)
    {
        const dictionary& electrode = subDict(electrodes[side]);
        const regionType& region = mesh.time().lookupObject<regionType>
        (
            electrode.get<word>("region")
        );
        regions_[side] = &region;
        phaseSystem& fluid
            = region.lookupObjectRef<phaseSystem>(phaseSystem::propertiesName);
        if (fluid.phases().size() != 1)
        {
            FatalIOErrorInFunction(electrode)
                << "Surface reactions require single-phase gas regions"
                << exit(FatalIOError);
        }
        phaseModel& phase = fluid.phases()[0];
        phases_[side] = &phase;
        if (phase.bulkReactionSource())
        {
            FatalIOErrorInFunction(electrode)
                << "Do not combine surface and volume electrochemistry"
                << exit(FatalIOError);
        }
        patches_[side]
            = region.boundaryMesh().findPatchID(electrode.get<word>("patch"));
        if (patches_[side] < 0)
        {
            FatalIOErrorInFunction(electrode)
                << "Unknown reaction patch" << exit(FatalIOError);
        }
        kineticElectrons_[side]
            = electrode.getOrDefault<scalar>("electrons", 2);
        j0_.set(side, Function1<scalar>::New("j0", electrode).ptr());
        const basicSpecieMixture& composition
            = refCast<const rhoReactionThermo>(phase.thermo()).composition();
        const dictionary& stoichiometry = electrode.subDict("stoichiometry");
        nu_[side].setSize(phase.Y().size(), Zero);
        for (const entry& species : stoichiometry)
        {
            const label speciesi = composition.species()[species.keyword()];
            nu_[side][speciesi] = stoichiometry.get<scalar>(species.keyword());
            const scalar mass = nu_[side][speciesi]*composition.W(speciesi);
            massBalance += mass;
            massScale += mag(mass);
        }
        const label patchi = patches_[side];
        refCast<surfaceReactionVelocityFvPatchVectorField>
        (
            phase.URef().boundaryFieldRef()[patchi]
        );
        massFlux_[side].setSize(phase.Y().size());
        forAll(phase.Y(), speciesi)
        {
            massFlux_[side].set
            (
                speciesi,
                new surfaceScalarField
                (
                    IOobject
                    (
                        "surfaceMassFlux." + phase.Y()[speciesi].name(),
                        mesh.time().timeName(),
                        region,
                        IOobject::NO_READ,
                        IOobject::AUTO_WRITE
                    ),
                    region,
                    dimensionedScalar(dimMass/dimTime, Zero)
                )
            );
        }
        for (volScalarField& Y : phase.YActiveRef())
        {
            refCast<surfaceReactionMassFractionFvPatchScalarField>
            (
                Y.boundaryFieldRef()[patchi]
            );
        }
        inert_[side]
            = composition.species()[phase.thermo().get<word>("inertSpecie")];
        totalMassFlux_.set
        (
            side,
            new surfaceScalarField
            (
                IOobject
                (
                    "surfaceMassFlux",
                    mesh.time().timeName(),
                    region,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                region,
                dimensionedScalar(dimMass/dimTime, Zero)
            )
        );
    }
    if (massScale <= 0 || mag(massBalance) > 1e-5*massScale)
    {
        FatalIOErrorInFunction(*this)
            << "Reaction stoichiometry does not conserve mass"
            << exit(FatalIOError);
    }

    const polyPatch& anode = regions_[0]->boundaryMesh()[patches_[0]];
    cathodeMap_.reset
    (
        new mappedPatchBase
        (
            anode,
            regions_[1]->name(),
            mappedPatchBase::NEARESTPATCHFACE,
            regions_[1]->boundaryMesh()[patches_[1]].name(),
            get<vector>("offset")
        )
    );
    const dictionary& heat = subDict("heat");
    heatRegion_
        = &mesh.time().lookupObject<regionType>(heat.get<word>("region"));
    heatPatch_
        = heatRegion_->boundaryMesh().findPatchID(heat.get<word>("patch"));
    if (heatPatch_ < 0)
    {
        FatalIOErrorInFunction(heat)
            << "Unknown heat-deposition patch" << exit(FatalIOError);
    }
    heatMap_.reset
    (
        new mappedPatchBase
        (
            anode,
            heatRegion_->name(),
            mappedPatchBase::NEARESTPATCHFACE,
            heatRegion_->boundaryMesh()[heatPatch_].name(),
            vector::zero
        )
    );
    checkMapping(cathodeMap_());
    checkMapping(heatMap_());
    Info<< "Selected independent surface electrochemistry for "
        << get<word>("cell") << nl << endl;
}


void Foam::surfaceElectroChemicalModel::checkMapping
(
    const mappedPatchBase& mapping
) const
{
    surfaceReaction::checkConformal
    (
        regions_[0]->boundary()[patches_[0]],
        mapping,
        *this
    );
}


void Foam::surfaceElectroChemicalModel::thermodynamics
(
    label side,
    const scalarField& temperature,
    scalarField& enthalpy,
    scalarField& gibbs
) const
{
    const phaseModel& phase = *phases_[side];
    const basicSpecieMixture& composition
        = refCast<const rhoReactionThermo>(phase.thermo()).composition();
    const label patchi = patches_[side];
    scalarField pressure(phase.thermo().p().boundaryField()[patchi]);
    scalarField sumYbyW(pressure.size(), Zero);
    forAll(phase.Y(), speciesi)
    {
        sumYbyW += phase.Y()[speciesi].boundaryField()[patchi]
            /composition.W(speciesi);
    }
    if (side == 1)
    {
        cathodeMap_->distribute(pressure);
    }
    const scalar R = constant::physicoChemical::R.value();
    forAll(phase.Y(), speciesi)
    {
        const scalar nu = nu_[side][speciesi];
        if (nu == 0)
        {
            continue;
        }
        scalarField moleFraction
        (
            phase.Y()[speciesi].boundaryField()[patchi]
            /(composition.W(speciesi)*sumYbyW)
        );
        if (side == 1)
        {
            cathodeMap_->distribute(moleFraction);
        }
        const scalar W = composition.W(speciesi)*1e-3;
        forAll(temperature, facei)
        {
            const scalar T = temperature[facei];
            const scalar p = pressure[facei];
            const scalar h = W*composition.Ha(speciesi, p, T);
            // Native Gibbs energy already contains the pressure dependence.
            const scalar g = h - T*W*composition.S(speciesi, p, T)
                + R*T*Foam::log(max(moleFraction[facei], SMALL));
            enthalpy[facei] += nu*h;
            gibbs[facei] += nu*g;
        }
    }
}


void Foam::surfaceElectroChemicalModel::setMassFlux
(
    label side,
    const scalarField& current
)
{
    phaseModel& phase = *phases_[side];
    const basicSpecieMixture& composition
        = refCast<const rhoReactionThermo>(phase.thermo()).composition();
    const label patchi = patches_[side];
    scalarField& total = totalMassFlux_[side].boundaryFieldRef()[patchi];
    total = Zero;
    const scalar F = constant::physicoChemical::F.value();
    forAll(phase.Y(), speciesi)
    {
        scalarField& flux
            = massFlux_[side][speciesi].boundaryFieldRef()[patchi];
        flux = nu_[side][speciesi]*composition.W(speciesi)*1e-3*current
            /(electrons_*F);
        total += flux;
    }
    scalarField sumY(total.size(), Zero);
    for (volScalarField& Yi : phase.YActiveRef())
    {
        fvPatchScalarField& Y = Yi.boundaryFieldRef()[patchi];
        Y.setUpdated(false);
        Y.evaluate();
        sumY += Y;
    }
    // The unsolved species closes both composition and mass-average diffusion.
    phase.YRef()[inert_[side]].boundaryFieldRef()[patchi] == scalar(1) - sumY;
    fvPatchVectorField& U = phase.URef().boundaryFieldRef()[patchi];
    U.setUpdated(false);
    U.evaluate();

    // Synchronise the prescribed pressure-correction boundary flux as well.
    phase.alphaRhoPhiRef().boundaryFieldRef()[patchi] == -total;
}


void Foam::surfaceElectroChemicalModel::correct()
{
    const label patchi = patches_[0];
    const scalarField& area = regions_[0]->magSf().boundaryField()[patchi];
    const surfaceScalarField mainTemperature
    (
        fvc::interpolate(mesh_.lookupObject<volScalarField>("T"))
    );
    const scalarField temperature
    (
        surfaceReaction::interfaceTemperature
        (
            mainTemperature,
            *regions_[0],
            patchi
        )
    );
    scalarField cathodeT
    (
        surfaceReaction::interfaceTemperature
        (
            mainTemperature,
            *regions_[1],
            patches_[1]
        )
    );
    cathodeMap_->distribute(cathodeT);
    scalarField deltaH(area.size(), Zero), deltaG(area.size(), Zero);
    thermodynamics(0, temperature, deltaH, deltaG);
    thermodynamics(1, temperature, deltaH, deltaG);
    const scalar F = constant::physicoChemical::F.value();
    const scalar R = constant::physicoChemical::R.value();
    scalarField E(-deltaG/(electrons_*F));
    scalarField resistance(asr_->value(temperature));
    scalarField j0a(j0_[0].value(temperature));
    scalarField j0c(j0_[1].value(cathodeT));
    j0a *= surfaceReaction::concentrationFactor
    (
        *phases_[0],
        patches_[0],
        subDict("anode")
    );
    scalarField cathodeFactor
    (
        surfaceReaction::concentrationFactor
        (
            *phases_[1],
            patches_[1],
            subDict("cathode")
        )
    );
    cathodeMap_->distribute(cathodeFactor);
    j0c *= cathodeFactor;
    if
    (
        gMin(resistance) <= 0 || gMin(j0a) < 0 || gMin(j0c) < 0
     || min(kineticElectrons_[0], kineticElectrons_[1]) <= 0
    )
    {
        FatalIOErrorInFunction(*this)
            << "ASR and electron numbers must be positive; exchange currents nonnegative"
            << exit(FatalIOError);
    }
    const scalarField ka(2*R*temperature/(kineticElectrons_[0]*F));
    const scalarField kc(2*R*cathodeT/(kineticElectrons_[1]*F));
    scalarField j(area.size(), Zero);
    const scalar voltage = surfaceReaction::voltage
    (
        control_.get<word>("mode") == "galvanostatic",
        target_->value(mesh_.time().value()),
        area,
        E,
        resistance,
        j0a,
        j0c,
        ka,
        kc,
        voltageTolerance_,
        currentTolerance_,
        maxIter_,
        j
    );
    const scalar totalArea = gSum(area);
    const scalar ibar = gSum(j*area)/totalArea;

    currentDensity_.boundaryFieldRef()[patchi] == j;
    equilibriumVoltage_.boundaryFieldRef()[patchi] == E;
    const scalarField current(j * area);
    setMassFlux(0, current);
    scalarField cathodeCurrent(current);
    cathodeMap_->reverseDistribute(cathodeCurrent, plusEqOp<scalar>());
    setMassFlux(1, cathodeCurrent);

    // Full reaction enthalpy minus electrical work, counted exactly once.
    scalarField heat((-deltaH/(electrons_*F) - voltage)*current);
    const scalar totalHeat = gSum(heat);
    heatMap_->reverseDistribute(heat, plusEqOp<scalar>());
    heat_ = dimensionedScalar(dimPower/dimVolume, Zero);
    const labelUList& cells = heatRegion_->boundary()[heatPatch_].faceCells();
    forAll(cells, facei)
    {
        const label celli = heatRegion_->cellMapIO()[cells[facei]];
        heat_[celli] += heat[facei]/mesh_.V()[celli];
    }
    state_.set("voltage", voltage);
    state_.set("ibar", ibar);
    state_.set("current", ibar*totalArea);
    state_.set("area", totalArea);
    state_.set("heat", totalHeat);
    state_.set("mappedHeat", gSum(heat_.primitiveField()*mesh_.V().field()));
    Info<< "Surface electrochemistry: ibar = " << ibar
        << " voltage = " << voltage << " current = " << ibar*totalArea
        << " heat = " << totalHeat << nl << endl;
}


void Foam::surfaceElectroChemicalModel::finalize()
{
    for (phaseModel* phase : phases_)
    {
        phase->correctThermo();
    }
    const scalarField current
    (
        currentDensity_.boundaryField()[patches_[0]]
        *regions_[0]->magSf().boundaryField()[patches_[0]]
    );
    setMassFlux(0, current);
    scalarField cathodeCurrent(current);
    cathodeMap_->reverseDistribute(cathodeCurrent, plusEqOp<scalar>());
    setMassFlux(1, cathodeCurrent);
}


void Foam::surfaceElectroChemicalModel::addHeat(fuelCellSystem& fuelCell) const
{
    fuelCell.Qdot() += heat_;
}
