/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "dustyGasTransport.H"
#include "dustyGasKernel.H"
#include "fsgDiffusionVolumes.H"
#include "fvc.H"
#include "zeroGradientFvPatchFields.H"
#include "diffusivityModelList.H"
#include "UPtrList.H"

namespace
{
//- Access internal faces or one patch using the same scalar-field interface.
const Foam::scalarField&
faceValues(const Foam::surfaceScalarField& field, Foam::label patchi)
{
    if (patchi < 0)
    {
        return field.primitiveField();
    }
    return field.boundaryField()[patchi];
}
}

Foam::dustyGasTransport::dustyGasTransport
(
    const fvMesh& mesh,
    const diffusivityModelList& models
)
:
    mesh_(mesh),
    active_(false),
    weight_
    (
        IOobject
        (
            "dgmWeight",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0),
        zeroGradientFvPatchScalarField::typeName
    ),
    epsTau_
    (
        IOobject
        (
            "dgmEpsTau",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0),
        zeroGradientFvPatchScalarField::typeName
    ),
    diameter_
    (
        IOobject
        (
            "dgmDiameter",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        mesh,
        dimensionedScalar("zero", dimLength, 0),
        zeroGradientFvPatchScalarField::typeName
    )
{
    forAll(models, i)
    {
        const diffusivityModel& model = models[i];
        if (!model.coupledFlux())
        {
            continue;
        }
        active_ = true;
        const dictionary& coeff = model.dict();
        const scalar eps = coeff.get<scalar>("porosity");
        const scalar tau = coeff.get<scalar>("tortuosity");
        const dimensionedScalar d = coeff.get<dimensionedScalar>("dPore");
        for (const label cell : model.cells())
        {
            weight_[cell] = 1;
            epsTau_[cell] = eps/tau;
            diameter_[cell] = d.value();
        }
    }
    if (!active_)
    {
        return;
    }
    weight_.correctBoundaryConditions();
    epsTau_.correctBoundaryConditions();
    diameter_.correctBoundaryConditions();
    Info<< "Enabled dusty-gas mass-average transport in " << mesh.name()
        << endl;
}


void Foam::dustyGasTransport::correct
(
    const PtrList<volScalarField>& Y,
    const PtrList<volScalarField>& X,
    const scalarField& W,
    const volScalarField& alpha,
    const volScalarField& rho,
    const volScalarField& T,
    const volScalarField& p,
    const PtrList<volScalarField>& diffusivity,
    label inertIndex
)
{
    if (!active_)
    {
        return;
    }
    const label n = Y.size();
    scalarField mw(W/1000), volume(n), x(n), gx(n), molar, mass;
    PtrList<surfaceScalarField> xf(n), gxf(n), base(n);
    const surfaceScalarField wf(linearInterpolate(weight_));
    const surfaceScalarField ef(linearInterpolate(epsTau_));
    const surfaceScalarField df(linearInterpolate(diameter_));
    const surfaceScalarField tf(fvc::interpolate(T));
    const surfaceScalarField pf(fvc::interpolate(p));
    const surfaceScalarField gp(fvc::snGrad(p));
    const surfaceScalarField ar(fvc::interpolate(alpha * rho));
    if (correction_.empty())
    {
        correction_.setSize(n);
        forAll(Y, i)
        {
            correction_.set
            (
                i,
                new surfaceScalarField
                (
                    IOobject
                    (
                        IOobject::groupName("dgmCorrection", Y[i].name()),
                        mesh_.time().timeName(),
                        mesh_,
                        IOobject::NO_READ,
                        IOobject::AUTO_WRITE
                    ),
                    mesh_,
                    dimensionedScalar("zero", dimMass/dimTime, 0)
                )
            );
        }
    }
    forAll(Y, i)
    {
        volume[i] = diffusivityModels::fsgDiffusionVolumes[Y[i].member()];
        xf.set(i, new surfaceScalarField(fvc::interpolate(X[i])));
        gxf.set(i, new surfaceScalarField(fvc::snGrad(X[i])));
        base.set
        (
            i,
            new surfaceScalarField
            (
                -ar*fvc::interpolate(diffusivity[i])*fvc::snGrad(Y[i])
                *mesh_.magSf()
            )
        );
        correction_[i] = dimensionedScalar("zero", dimMass/dimTime, 0);
    }
    // The unsolved inert species carries the negative sum of active fluxes.
    base[inertIndex] = dimensionedScalar("zero", dimMass/dimTime, 0);
    forAll(Y, i)
    {
        if (i != inertIndex)
        {
            base[inertIndex] -= base[i];
        }
    }

    // Internal and boundary faces use the same conservative flux assembly.
    UPtrList<const scalarField> xFaces(n), gradXFaces(n), baseFaces(n);
    UPtrList<scalarField> correctionFaces(n);
    for (label patchi = -1; patchi < mesh_.boundary().size(); ++patchi)
    {
        const scalarField& weight = faceValues(wf, patchi);
        const scalarField& temperature = faceValues(tf, patchi);
        const scalarField& pressure = faceValues(pf, patchi);
        const scalarField& gradP = faceValues(gp, patchi);
        const scalarField& epsTau = faceValues(ef, patchi);
        const scalarField& diameter = faceValues(df, patchi);
        const scalarField& areas = faceValues(mesh_.magSf(), patchi);
        forAll(Y, i)
        {
            xFaces.set(i, &faceValues(xf[i], patchi));
            gradXFaces.set(i, &faceValues(gxf[i], patchi));
            baseFaces.set(i, &faceValues(base[i], patchi));
        }
        // Bind views once per patch, not once per face and species.
        if (patchi < 0)
        {
            forAll(Y, i)
            {
                correctionFaces.set(i, &correction_[i].primitiveFieldRef());
            }
        }
        else
        {
            forAll(Y, i)
            {
                correctionFaces.set
                (
                    i,
                    &correction_[i].boundaryFieldRef()[patchi]
                );
            }
        }
        forAll(weight, facei)
        {
            const scalar w = weight[facei];
            if (w <= SMALL)
            {
                continue;
            }
            forAll(Y, i)
            {
                x[i] = max(xFaces[i][facei], scalar(0));
                gx[i] = gradXFaces[i][facei];
            }
            const scalar sumX = sum(x);
            if (sumX <= SMALL)
            {
                FatalErrorInFunction << "Invalid DGM mole fractions"
                    << exit(FatalError);
            }
            x /= sumX;
            // Enforce sum(grad(X))=0 without changing the common snapshot.
            gx -= x*sum(gx);
            dustyGasDiffusion::flux
            (
                x,
                mw,
                volume,
                gx,
                temperature[facei],
                pressure[facei],
                gradP[facei],
                epsTau[facei]/w,
                diameter[facei]/w,
                molar,
                mass
            );
            const scalar area = areas[facei];
            forAll(Y, i)
            {
                correctionFaces[i][facei]
                    = w*(mass[i]*area - baseFaces[i][facei]);
            }
        }
    }
}


// ************************************************************************* //
