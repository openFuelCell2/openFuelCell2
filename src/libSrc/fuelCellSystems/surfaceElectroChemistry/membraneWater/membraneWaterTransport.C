/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "membraneWaterTransport.H"
#include "membraneWaterContentFvPatchScalarField.H"
#include "regionType.H"
#include "FaceCellWave.H"
#include "wallPointData.H"
#include "globalIndex.H"
#include "fvCFD.H"
#include "constants.H"

Foam::membraneWaterTransport::membraneWaterTransport
(
    const regionType& mesh,
    const dictionary& dict
)
:
    mesh_(mesh),
    dict_(dict),
    concentration_("rhoOnEW", dimMoles/dimVolume, dict),
    nd_(dict.get<scalar>("nd")),
    diffusionScale_(dict.getOrDefault<scalar>("diffusionScale", 1)),
    lambda_
    (
        IOobject
        (
            "lambda",
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    ),
    diffusivity_
    (
        IOobject
        (
            "Dwm",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimArea/dimTime, Zero),
        zeroGradientFvPatchScalarField::typeName
    ),
    conductivity_
    (
        IOobject
        (
            "membraneConductivity",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar
        (
            dimCurrent*dimCurrent/dimPower/dimLength,
            Zero
        ),
        zeroGradientFvPatchScalarField::typeName
    ),
    current_
    (
        IOobject
        (
            "membraneCurrent",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimCurrent, Zero)
    ),
    drag_
    (
        IOobject
        (
            "membraneWaterDrag",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimMoles/dimTime, Zero)
    ),
    diffusion_
    (
        IOobject
        (
            "membraneWaterDiffusion",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimMoles*dimLength/dimTime, Zero)
    ),
    exchange_
    (
        IOobject
        (
            "membraneWaterExchange",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimMoles/dimTime, Zero)
    ),
    equilibrium_
    (
        IOobject
        (
            "membraneWaterEquilibrium",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimMoles/dimTime, Zero)
    )
{
    if (concentration_.value() <= 0 || nd_ < 0 || diffusionScale_ <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "Invalid membrane material coefficients" << exit(FatalIOError);
    }
    const wordList names(dict.get<wordList>("patches"));
    forAll(patches_, side)
    {
        patches_[side] = mesh.boundaryMesh().findPatchID(names[side]);
        if (patches_[side] < 0)
        {
            FatalIOErrorInFunction(dict)
                << "Unknown membrane patch "
                << names[side] << exit(FatalIOError);
        }
        refCast<membraneWaterContentFvPatchScalarField>
        (
            lambda_.boundaryFieldRef()[patches_[side]]
        );
    }
    normal_ = -gSum(mesh.Sf().boundaryField()[patches_[0]])
        /gSum(mesh.magSf().boundaryField()[patches_[0]]);
    if (mag(normal_) < 1 - 1e-6)
    {
        FatalIOErrorInFunction(dict)
            << "The membrane must be a straight planar extrusion"
            << exit(FatalIOError);
    }
    const_cast<regionType&>(mesh_).setFluxRequired("lambda");
    createColumns();
}


void Foam::membraneWaterTransport::createColumns()
{
    const polyPatch& patch = mesh_.boundaryMesh()[patches_[0]];
    const globalIndex globalFaces(patch.size());
    labelList seeds(patch.size());
    List<wallPointData<label>> values(patch.size());
    forAll(seeds, facei)
    {
        seeds[facei] = patch.start() + facei;
        values[facei] = wallPointData<label>
        (
            patch.faceCentres()[facei],
            globalFaces.toGlobal(facei),
            0
        );
    }
    List<wallPointData<label>> faces(mesh_.nFaces()), cells(mesh_.nCells());
    FaceCellWave<wallPointData<label>> wave
    (
        mesh_,
        seeds,
        values,
        faces,
        cells,
        returnReduce(mesh_.nCells(), sumOp<label>()) + 1
    );
    if (returnReduce(wave.nUnvisitedCells(), sumOp<label>()))
    {
        FatalIOErrorInFunction(dict_)
            << "Unconnected membrane cells" << exit(FatalIOError);
    }
    columns_.setSize(mesh_.nCells() + mesh_.nFaces());
    forAll(cells, celli)
    {
        columns_[celli] = cells[celli].data();
    }
    forAll(faces, facei)
    {
        columns_[mesh_.nCells() + facei] = faces[facei].data();
    }
    List<Map<label>> compactMap;
    distribution_.reset(new mapDistribute(globalFaces, columns_, compactMap));
}


Foam::scalarField
Foam::membraneWaterTransport::sumColumns(const scalarField& cells) const
{
    scalarField result(distribution_->constructSize(), Zero);
    forAll(cells, celli)
    {
        result[columns_[celli]] += cells[celli];
    }
    mapDistributeBase::distribute
    (
        Pstream::defaultCommsType,
        distribution_->schedule(),
        mesh_.boundary()[patches_[0]].size(),
        distribution_->constructMap(),
        false,
        distribution_->subMap(),
        false,
        result,
        scalar(0),
        plusEqOp<scalar>(),
        flipOp(),
        UPstream::msgType(),
        distribution_->comm()
    );
    return result;
}


void Foam::membraneWaterTransport::correct(const scalarField& temperature)
{
    forAll(lambda_, celli)
    {
        const scalar w = lambda_[celli];
        const scalar T = temperature[celli];
        const scalar factor = diffusionScale_*exp(-2436/T);
        diffusivity_[celli] = factor
            *(w <= 3 ? 3.1e-7*w*(exp(0.28*w) - 1)
                      : 4.17e-8*w*(161*exp(-w) + 1));
        conductivity_[celli] = (w >= 1 ? 0.514*w - 0.326 : 0.1879*w)
            *exp(1268*(1/303.0 - 1/T));
    }
    if (gMin(lambda_) <= 0)
    {
        FatalErrorInFunction << "Membrane water content must remain positive"
            << exit(FatalError);
    }
    diffusivity_.correctBoundaryConditions();
    conductivity_.correctBoundaryConditions();
    diffusion_
        = concentration_*fvc::interpolate(diffusivity_)*mesh_.magSf();
}


Foam::scalarField Foam::membraneWaterTransport::resistance() const
{
    return sumColumns(mesh_.V().field()/conductivity_.primitiveField())
        /mesh_.magSf().boundaryField()[patches_[0]];
}


void Foam::membraneWaterTransport::setCurrent(const scalarField& currentDensity)
{
    scalarField values(currentDensity);
    distribution_->distribute(values);
    scalarField& internal = current_.primitiveFieldRef();
    forAll(internal, facei)
    {
        internal[facei] = values[columns_[mesh_.nCells() + facei]]
            *(normal_ & mesh_.Sf()[facei]);
    }
    forAll(current_.boundaryField(), patchi)
    {
        const polyPatch& patch = mesh_.boundaryMesh()[patchi];
        scalarField& flux = current_.boundaryFieldRef()[patchi];
        forAll(flux, facei)
        {
            flux[facei]
                = values[columns_[mesh_.nCells() + patch.start() + facei]]
                *(normal_ & mesh_.Sf().boundaryField()[patchi][facei]);
        }
    }
    // Nearest columns are valid only when they conserve current locally.
    const scalar scale = gMax
    (
        mag(currentDensity)*mesh_.magSf().boundaryField()[patches_[0]]
    );
    const scalar imbalance
        = gMax(mag(fvc::div(current_)().primitiveField())*mesh_.V().field());
    if (scale > 0 && imbalance > 1e-8*scale)
    {
        FatalErrorInFunction
            << "Current columns are not conservative; use an extruded membrane"
            << exit(FatalError);
    }
    drag_ = nd_*current_/constant::physicoChemical::F;
}


void Foam::membraneWaterTransport::setExchange
(
    label side,
    const scalarField& gas,
    const scalarField& liquid,
    const scalarField& gasEquilibrium,
    scalar liquidEquilibrium
)
{
    const label patchi = patches_[side];
    const scalarField scale
    (
        concentration_.value()*mesh_.magSf().boundaryField()[patchi]
    );
    exchange_.boundaryFieldRef()[patchi] == scale*(gas + liquid);
    equilibrium_.boundaryFieldRef()[patchi]
        == scale*(gas*gasEquilibrium + liquid*liquidEquilibrium);
}


void Foam::membraneWaterTransport::solve()
{
    lambda_.storeOldTimes();
    fvScalarMatrix equation
    (
        fvm::ddt(concentration_, lambda_)
        + fvm::div(drag_, lambda_, "div(membraneWaterDrag,lambda)")
        - fvm::laplacian(concentration_*diffusivity_, lambda_)
    );
    equation.relax();
    equation.solve();
}


const Foam::fvPatchScalarField&
Foam::membraneWaterTransport::boundary(label side) const
{
    return lambda_.boundaryField()[patches_[side]];
}


Foam::scalar Foam::membraneWaterTransport::inventory() const
{
    return concentration_.value()
        *gSum(lambda_.primitiveField()*mesh_.V().field());
}


Foam::scalarField Foam::membraneWaterTransport::waterFlux(label side) const
{
    const label patchi = patches_[side];
    const fvPatchScalarField& water = lambda_.boundaryField()[patchi];
    return drag_.boundaryField()[patchi]*water
        - diffusion_.boundaryField()[patchi]*water.snGrad();
}


Foam::scalar Foam::membraneWaterTransport::storageRate() const
{
    return concentration_.value()
        *gSum(fvc::ddt(lambda_)().primitiveField()*mesh_.V().field());
}
