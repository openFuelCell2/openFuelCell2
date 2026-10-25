/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "pemSurfaceElectroChemicalModel.H"
#include "surfaceReactionTools.H"
#include "surfaceReactionCurrent.H"
#include "surfacePhaseMassFractionFvPatchScalarField.H"
#include "surfacePhaseFractionFvPatchScalarField.H"
#include "surfacePhaseMassFluxVelocityFvPatchVectorField.H"
#include "regionType.H"
#include "phaseSystem.H"
#include "rhoReactionThermo.H"
#include "fuelCellSystem.H"
#include "fvCFD.H"
#include "addToRunTimeSelectionTable.H"
#include "constants.H"

namespace Foam
{
defineTypeNameAndDebug(pemSurfaceElectroChemicalModel, 0);
addToRunTimeSelectionTable
(
    surfaceReactionModel,
    pemSurfaceElectroChemicalModel,
    mesh
);
}

namespace
{
//- Store a produced mass rate, positive into the fluid [kg/s per face].
Foam::surfaceScalarField*
massRate(const Foam::fvMesh& mesh, const Foam::word& name)
{
    return new Foam::surfaceScalarField
    (
        Foam::IOobject
        (
            name,
            mesh.time().timeName(),
            mesh,
            Foam::IOobject::NO_READ,
            Foam::IOobject::AUTO_WRITE
        ),
        mesh,
        Foam::dimensionedScalar(Foam::dimMass/Foam::dimTime, Foam::Zero)
    );
}
}

Foam::pemSurfaceElectroChemicalModel::pemSurfaceElectroChemicalModel
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    surfaceReactionModel(dict),
    mesh_(mesh),
    control_(surfaceReaction::surfaceControl(mesh, get<word>("cell"))),
    liquid_(nullptr),
    membraneMesh_
    (
        mesh.time().lookupObject<regionType>
        (
            subDict("membrane").get<word>("region")
        )
    ),
    membrane_(membraneMesh_, subDict("membrane")),
    transfer_(subDict("membrane").subDict("transfer"), mesh),
    gasMap_(2),
    j0_(2),
    contactResistance_(Function1<scalar>::New("contactASR", *this)),
    target_
    (
        Function1<scalar>::New
        (
            control_.get<word>("mode") == "galvanostatic" ? "ibar"
                                                            : "voltage",
            control_
        )
    ),
    currentDensity_
    (
        IOobject
        (
            "surfaceCurrent",
            mesh.time().timeName(),
            membraneMesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        membraneMesh_,
        dimensionedScalar(dimCurrent/dimArea, Zero)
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
    sorptionHeat_
    (
        dimensionedScalar
        (
            "sorptionHeat",
            dimEnergy/dimMoles,
            subDict("membrane")
        )
              .value()
    )
{
    const word mode(control_.get<word>("mode"));
    if (mode != "galvanostatic" && mode != "potentiostatic")
    {
        FatalIOErrorInFunction(control_)
            << "Invalid surface control mode" << exit(FatalIOError);
    }
    const wordList names({ "anode", "cathode" });
    forAll(names, side)
    {
        const dictionary& electrode = subDict(names[side]);
        const regionType& region = mesh.time().lookupObject<regionType>
        (
            electrode.get<word>("region")
        );
        regions_[side] = &region;
        phaseSystem& fluid
            = region.lookupObjectRef<phaseSystem>(phaseSystem::propertiesName);
        if (fluid.phases().size() != (side == 0 ? 1 : 2))
        {
            FatalIOErrorInFunction(electrode)
                << "PEM requires single anode gas and two cathode phases"
                << exit(FatalIOError);
        }
        gas_[side] = side == 0
            ? &fluid.phases()[0]
            : &fluid.phases()[electrode.get<word>("gasPhase")];
        phaseModel& gas = *gas_[side];
        if (gas.bulkReactionSource())
        {
            FatalIOErrorInFunction(electrode)
                << "Do not combine surface and volume electrochemistry"
                << exit(FatalIOError);
        }
        gasPatches_[side]
            = region.boundaryMesh().findPatchID(electrode.get<word>("patch"));
        if (gasPatches_[side] < 0)
        {
            FatalIOErrorInFunction(electrode)
                << "Unknown gas interface" << exit(FatalIOError);
        }
        const label patchi = gasPatches_[side];
        if (side == 1)
        {
            liquid_ = &fluid.phases()[electrode.get<word>("liquidPhase")];
        }
        const basicSpecieMixture& composition
            = refCast<const rhoReactionThermo>(gas.thermo()).composition();
        inert_[side]
            = composition.species()[gas.thermo().get<word>("inertSpecie")];
        j0_.set(side, Function1<scalar>::New("j0", electrode).ptr());
        speciesRates_[side].setSize(gas.Y().size());
        forAll(gas.Y(), speciesi)
        {
            speciesRates_[side].set
            (
                speciesi,
                massRate
                (
                    region,
                    "surfaceSpeciesMassFlux." + gas.Y()[speciesi].name()
                )
            );
        }
        for (volScalarField& Y : gas.YActiveRef())
        {
            refCast<surfacePhaseMassFractionFvPatchScalarField>
            (
                Y.boundaryFieldRef()[patchi]
            );
        }
        phaseRates_[side].setSize(fluid.phases().size());
        for (phaseModel& phase : fluid.phases())
        {
            phaseRates_[side].set
            (
                phase.index(),
                massRate
                (
                    region,
                    IOobject::groupName("surfacePhaseMassFlux", phase.name())
                )
            );
            refCast<surfacePhaseMassFluxVelocityFvPatchVectorField>
            (
                phase.URef().boundaryFieldRef()[patchi]
            );
            if (!fluid.isSinglePhase())
            {
                refCast<surfacePhaseFractionFvPatchScalarField>
                (
                    phase.boundaryFieldRef()[patchi]
                );
            }
        }
        const polyPatch& membranePatch
            = membraneMesh_.boundaryMesh()[membrane_.patch(side)];
        gasMap_.set
        (
            side,
            new mappedPatchBase
            (
                membranePatch,
                region.name(),
                mappedPatchBase::NEARESTPATCHFACE,
                electrode.get<word>("patch"),
                vector::zero
            )
        );
        surfaceReaction::checkConformal
        (
            membraneMesh_.boundary()[membrane_.patch(side)],
            gasMap_[side],
            *this
        );
    }
    const dictionary& liquidType = liquid_->thermo().subDict("thermoType");
    if
    (
        liquidType.get<word>("thermo") != "hPolynomial"
     || liquidType.get<word>("equationOfState") != "icoPolynomial"
    )
    {
        FatalIOErrorInFunction(liquidType)
            << "PEM surface liquid thermo currently requires hPolynomial/icoPolynomial"
            << exit(FatalIOError);
    }
    liquidThermo_.reset
    (
        new hPolynomialThermo<icoPolynomial<specie>>
        (
            liquid_->thermo().subDict("mixture")
        )
    );
    pairMap_.reset
    (
        new mappedPatchBase
        (
            membraneMesh_.boundaryMesh()[membrane_.patch(0)],
            membraneMesh_.name(),
            mappedPatchBase::NEARESTPATCHFACE,
            membraneMesh_.boundaryMesh()[membrane_.patch(1)].name(),
            get<vector>("offset")
        )
    );
    surfaceReaction::checkConformal
    (
        membraneMesh_.boundary()[membrane_.patch(0)],
        pairMap_(),
        *this
    );
}


void Foam::pemSurfaceElectroChemicalModel::gasThermodynamics
(
    label side,
    const word& species,
    const scalarField& temperature,
    scalarField& enthalpy,
    scalarField& gibbs
) const
{
    const phaseModel& gas = *gas_[side];
    const label patchi = gasPatches_[side];
    const basicSpecieMixture& composition
        = refCast<const rhoReactionThermo>(gas.thermo()).composition();
    const label index = composition.species()[species];
    scalarField sumYbyW(gas.boundaryField()[patchi].size(), Zero);
    forAll(gas.Y(), speciesi)
    {
        sumYbyW += gas.Y()[speciesi].boundaryField()[patchi]
            /composition.W(speciesi);
    }
    scalarField moleFraction
    (
        gas.Y()[index].boundaryField()[patchi]
        /(composition.W(index)*sumYbyW)
    );
    scalarField pressure(gas.thermo().p().boundaryField()[patchi]);
    gasMap_[side].distribute(moleFraction);
    gasMap_[side].distribute(pressure);
    if (side == 1)
    {
        pairMap_->distribute(moleFraction);
        pairMap_->distribute(pressure);
    }
    const scalar W = composition.W(index)*1e-3;
    const scalar R = constant::physicoChemical::R.value();
    enthalpy.setSize(temperature.size());
    gibbs.setSize(temperature.size());
    forAll(temperature, facei)
    {
        const scalar T = temperature[facei], p = pressure[facei];
        enthalpy[facei] = W*composition.Ha(index, p, T);
        gibbs[facei] = enthalpy[facei] - T*W*composition.S(index, p, T)
            + R*T*log(max(moleFraction[facei], SMALL));
    }
}


void Foam::pemSurfaceElectroChemicalModel::applyBoundary(label side)
{
    phaseSystem& fluid = regions_[side]->lookupObjectRef<phaseSystem>
    (
        phaseSystem::propertiesName
    );
    const label patchi = gasPatches_[side];
    phaseModel& gas = *gas_[side];
    for (phaseModel& phase : fluid.phases())
    {
        if (!fluid.isSinglePhase())
        {
            fvPatchScalarField& alpha = phase.boundaryFieldRef()[patchi];
            alpha.setUpdated(false);
            alpha.evaluate();
        }
    }
    scalarField sumY(gas.boundaryField()[patchi].size(), Zero);
    for (volScalarField& Y : gas.YActiveRef())
    {
        fvPatchScalarField& patchY = Y.boundaryFieldRef()[patchi];
        patchY.setUpdated(false);
        patchY.evaluate();
        sumY += patchY;
    }
    gas.YRef()[inert_[side]].boundaryFieldRef()[patchi] == scalar(1) - sumY;
    scalarField mixtureVolume(sumY.size(), Zero);
    for (phaseModel& phase : fluid.phases())
    {
        fvPatchVectorField& U = phase.URef().boundaryFieldRef()[patchi];
        U.setUpdated(false);
        U.evaluate();
        const tmp<volScalarField> rho(phase.rho());
        const scalarField& rate
            = phaseRates_[side][phase.index()].boundaryField()[patchi];
        const scalarField volume(-rate/rho().boundaryField()[patchi]);
        phase.phiRef().boundaryFieldRef()[patchi] == (U & U.patch().Sf());
        phase.alphaPhiRef().boundaryFieldRef()[patchi] == volume;
        phase.alphaRhoPhiRef().boundaryFieldRef()[patchi] == -rate;
        mixtureVolume += volume;
    }
    fluid.phi().boundaryFieldRef()[patchi] == mixtureVolume;
}


void Foam::pemSurfaceElectroChemicalModel::correct()
{
    const scalar F = constant::physicoChemical::F.value();
    const scalar R = constant::physicoChemical::R.value();
    const scalar Wwater = liquidThermo_->W()*1e-3;
    const surfaceScalarField mainT
    (
        fvc::interpolate(mesh_.lookupObject<volScalarField>("T"))
    );
    FixedList<scalarField, 2> temperature;
    forAll(temperature, side)
    {
        temperature[side] = surfaceReaction::interfaceTemperature
        (
            mainT,
            membraneMesh_,
            membrane_.patch(side)
        );
    }
    scalarField cellTemperature(membraneMesh_.nCells());
    const volScalarField& mainCellT = mesh_.lookupObject<volScalarField>("T");
    forAll(cellTemperature, celli)
    {
        cellTemperature[celli] = mainCellT[membraneMesh_.cellMapIO()[celli]];
    }
    membrane_.correct(cellTemperature);
    const scalarField& T = temperature[0];
    const scalarField& area
        = membraneMesh_.magSf().boundaryField()[membrane_.patch(0)];
    scalarField hHydrogen, gHydrogen, hOxygen, gOxygen;
    gasThermodynamics(0, "H2", T, hHydrogen, gHydrogen);
    gasThermodynamics(1, "O2", T, hOxygen, gOxygen);
    scalarField pressure(liquid_->thermo().p().boundaryField()[gasPatches_[1]]);
    gasMap_[1].distribute(pressure);
    pairMap_->distribute(pressure);
    scalarField hWater(T.size()), gWater(T.size());
    forAll(T, facei)
    {
        hWater[facei] = Wwater*liquidThermo_->Ha(pressure[facei], T[facei]);
        gWater[facei] = hWater[facei]
            - Wwater*T[facei]*liquidThermo_->S(pressure[facei], T[facei]);
    }
    const scalarField deltaH(hWater - hHydrogen - 0.5*hOxygen);
    const scalarField E(-(gWater - gHydrogen - 0.5*gOxygen)/(2*F));
    const scalarField membraneResistance(membrane_.resistance());
    const scalarField resistance
    (
        membraneResistance + contactResistance_->value(T)
    );
    FixedList<scalarField, 2> j0;
    forAll(j0, side)
    {
        scalarField available
        (
            gas_[side]->boundaryField()[gasPatches_[side]].patchInternalField()
        );
        gasMap_[side].distribute(available);
        scalarField localJ0(j0_[side].value(temperature[side]));
        scalarField factor
        (
            surfaceReaction::concentrationFactor
            (
                *gas_[side],
                gasPatches_[side],
                subDict(side == 0 ? "anode" : "cathode")
            )
        );
        gasMap_[side].distribute(factor);
        localJ0 *= factor;
        j0[side] = localJ0*pow(max(available, scalar(0)), 1.5);
        if (side == 1)
        {
            pairMap_->distribute(j0[side]);
        }
    }
    scalarField cathodeT(temperature[1]);
    pairMap_->distribute(cathodeT);
    const scalarField ka(R*T/F), kc(R*cathodeT/F);
    scalarField j(T.size(), Zero);
    if (gMin(resistance) <= 0 || gMin(j0[0]) < 0 || gMin(j0[1]) < 0)
    {
        FatalErrorInFunction << "Invalid PEM resistance or exchange current"
            << exit(FatalError);
    }
    const scalar voltage = surfaceReaction::voltage
    (
        control_.get<word>("mode") == "galvanostatic",
        target_->value(mesh_.time().value()),
        area,
        E,
        resistance,
        j0[0],
        j0[1],
        ka,
        kc,
        getOrDefault<scalar>("voltageTolerance", 1e-10),
        getOrDefault<scalar>("currentTolerance", 1e-6),
        getOrDefault<label>("maxIter", 80),
        j
    );
    if (gMin(j) < 0)
    {
        FatalErrorInFunction
            << "PEM surface currently requires the fuel-cell current direction"
            << exit(FatalError);
    }
    currentDensity_.boundaryFieldRef()[membrane_.patch(0)] == j;
    membrane_.setCurrent(j);

    FixedList<scalarField, 2> kg, kl, lambdaGas;
    forAll(kg, side)
    {
        scalarField gasTemperature(temperature[side]);
        gasMap_[side].reverseDistribute(gasTemperature);
        transfer_.coefficients
        (
            *gas_[side],
            side == 1 ? liquid_ : nullptr,
            gasPatches_[side],
            gasTemperature,
            kg[side],
            kl[side],
            lambdaGas[side]
        );
        gasMap_[side].distribute(kg[side]);
        gasMap_[side].distribute(kl[side]);
        gasMap_[side].distribute(lambdaGas[side]);
        membrane_.setExchange
        (
            side,
            kg[side],
            kl[side],
            lambdaGas[side],
            transfer_.liquidEquilibrium()
        );
    }
    membrane_.solve();
    const scalar waterAfter = membrane_.inventory();

    scalarField columnCurrent(j * area);
    scalarField cathodeCurrent(columnCurrent);
    pairMap_->reverseDistribute(cathodeCurrent);
    heat_ = dimensionedScalar(dimPower/dimVolume, Zero);
    scalarField reactionHeat((-deltaH/(2*F) - voltage)*columnCurrent);
    const scalar totalReactionHeat = gSum(reactionHeat);
    const labelUList& anodeCells
        = membraneMesh_.boundary()[membrane_.patch(0)].faceCells();
    forAll(anodeCells, facei)
    {
        const label mainCell = membraneMesh_.cellMapIO()[anodeCells[facei]];
        heat_[mainCell] += reactionHeat[facei]/mesh_.V()[mainCell];
    }

    scalar totalWaterOut = 0, exchangeResidual = 0, sorptionPower = 0;
    for (label side = 0; side < 2; ++side)
    {
        const label membranePatch = membrane_.patch(side);
        const scalarField& membraneArea
            = membraneMesh_.magSf().boundaryField()[membranePatch];
        const scalarField& lambda = membrane_.boundary(side);
        scalarField gasOut
        (
            membrane_.concentration()*membraneArea*kg[side]
            *(lambda - lambdaGas[side])
        );
        scalarField liquidOut
        (
            membrane_.concentration()*membraneArea*kl[side]
            *(lambda - transfer_.liquidEquilibrium())
        );
        exchangeResidual
            += gSum(mag(membrane_.waterFlux(side) - gasOut - liquidOut));
        totalWaterOut += gSum(gasOut + liquidOut);

        // Sorption heat uses one bound-water enthalpy referenced to liquid.
        scalarField gasTemperature(temperature[side]);
        gasMap_[side].reverseDistribute(gasTemperature);
        const phaseModel& gas = *gas_[side];
        const basicSpecieMixture& composition
            = refCast<const rhoReactionThermo>(gas.thermo()).composition();
        const label waterIndex = composition.species()["H2O"];
        const scalarField& gasPressure
            = gas.thermo().p().boundaryField()[gasPatches_[side]];
        scalarField hVapour(gasTemperature.size()),
            hLiquid(gasTemperature.size());
        forAll(hVapour, facei)
        {
            hVapour[facei] = Wwater
                *composition.Ha
                (
                    waterIndex,
                    gasPressure[facei],
                    gasTemperature[facei]
                );
            hLiquid[facei] = Wwater
                *liquidThermo_->Ha(gasPressure[facei], gasTemperature[facei]);
        }
        gasMap_[side].distribute(hVapour);
        gasMap_[side].distribute(hLiquid);
        const scalarField sorption
        (
            gasOut*(hLiquid - sorptionHeat_ - hVapour)
            - liquidOut*sorptionHeat_
        );
        sorptionPower += gSum(sorption);
        const labelUList& cells
            = membraneMesh_.boundary()[membranePatch].faceCells();
        forAll(cells, facei)
        {
            const label mainCell = membraneMesh_.cellMapIO()[cells[facei]];
            heat_[mainCell] += sorption[facei]/mesh_.V()[mainCell];
        }

        scalarField current(side == 0 ? columnCurrent : cathodeCurrent);
        gasMap_[side].reverseDistribute(current);
        gasMap_[side].reverseDistribute(gasOut);
        gasMap_[side].reverseDistribute(liquidOut);
        const label patchi = gasPatches_[side];
        forAll(speciesRates_[side], speciesi)
        {
            speciesRates_[side][speciesi].boundaryFieldRef()[patchi]
                == scalar(0);
        }
        const word reactant(side == 0 ? "H2" : "O2");
        const label speciesi = composition.species()[reactant];
        speciesRates_[side][speciesi].boundaryFieldRef()[patchi]
            == -composition.W(speciesi)*1e-3*current
                /((side == 0 ? 2 : 4)*F);
        speciesRates_[side][waterIndex].boundaryFieldRef()[patchi]
            == gasOut*Wwater;
        scalarField& total
            = phaseRates_[side][gas.index()].boundaryFieldRef()[patchi];
        total = Zero;
        forAll(speciesRates_[side], i)
        {
            total += speciesRates_[side][i].boundaryField()[patchi];
        }
        if (side == 1)
        {
            phaseRates_[side][liquid_->index()].boundaryFieldRef()[patchi]
                == (current/(2*F) + liquidOut)*Wwater;
        }
        applyBoundary(side);
    }
    const scalar areaSum = gSum(area);
    const scalar mean = gSum(columnCurrent)/areaSum;
    state_.set("voltage", voltage);
    state_.set("ibar", mean);
    state_.set("current", gSum(columnCurrent));
    state_.set("area", areaSum);
    state_.set("membraneResistance", gSum(membraneResistance*area)/areaSum);
    state_.set("reactionHeat", totalReactionHeat);
    state_.set("sorptionHeat", sorptionPower);
    state_.set("mappedHeat", gSum(heat_.primitiveField()*mesh_.V().field()));
    state_.set("membraneWater", waterAfter);
    state_.set("waterOut", totalWaterOut);
    state_.set("waterBalance", membrane_.storageRate() + totalWaterOut);
    state_.set("interfaceWaterError", exchangeResidual);
    Info<< "PEM surface: ibar = " << mean << " voltage = " << voltage
        << " membraneWater = " << waterAfter
        << " waterBalance = " << membrane_.storageRate() + totalWaterOut << nl
        << endl;
}


void Foam::pemSurfaceElectroChemicalModel::finalize()
{
    scalar fluxError = 0;
    for (label side = 0; side < 2; ++side)
    {
        phaseSystem& fluid = regions_[side]->lookupObjectRef<phaseSystem>
        (
            phaseSystem::propertiesName
        );
        for (phaseModel& phase : fluid.phases())
        {
            const scalar phaseError = gSum
            (
                mag
                (
                    phase.alphaRhoPhi()().boundaryField()[gasPatches_[side]]
                    + phaseRates_[side][phase.index()]
                          .boundaryField()[gasPatches_[side]]
                )
            );
            fluxError += phaseError;
            phase.correctThermo();
        }
        applyBoundary(side);
    }
    state_.set("phaseFluxError", fluxError);
}


void Foam::pemSurfaceElectroChemicalModel::addHeat
(
    fuelCellSystem& fuelCell
) const
{
    fuelCell.Qdot() += heat_;
}
