/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Keysight Technologies
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "distributed.H"
#include "fvMeshDistribute.H"
#include "mapDistributePolyMesh.H"
#include "dynamicRefineFvMesh.H"
#include "dynamicMotionSolverFvMesh.H"
#include "decompositionMethod.H"
#include "decompositionModel.H"
#include "ListOps.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace balanceModels
{
    defineTypeNameAndDebug(distributed, 0);
    addToRunTimeSelectionTable(balanceModel, distributed, dictionary);
}
}


// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace
{
//- Largest-remainder transformation of scalar weights into integer
//  weights summing to 'targetSum', preserving the relative ratios of
//  positive entries as closely as possible. Non-positive entries map
//  to zero. Tie-breaking on equal remainders is by ascending index
//  (stable sort by Foam::sortedOrder).
Foam::labelList transformToIntegers
(
    const Foam::scalarField& w,
    const Foam::label targetSum = 1000000   // larger -> smaller rel. error
)
{
    using namespace Foam;

    const label n = w.size();
    labelList out(n, 0);

    if (n == 0 || targetSum <= 0)
    {
        return out;
    }

    // Sum of positive weights
    scalar sumW = 0;
    for (label i = 0; i < n; ++i)
    {
        if (w[i] > SMALL)
        {
            sumW += w[i];
        }
    }

    if (sumW <= SMALL)
    {
        return out;
    }

    // Base allocation by floor; fractional remainders kept for top-up
    scalarField rem(n, Foam::zero{});
    label assigned = 0;
    for (label i = 0; i < n; ++i)
    {
        const scalar wn = (w[i] > SMALL) ? w[i]/sumW : scalar(0);
        const scalar raw = wn*scalar(targetSum);
        out[i] = label(std::floor(raw));
        rem[i] = raw - scalar(out[i]);
        assigned += out[i];
    }

    // Distribute remaining seats to the largest remainders.
    // Foam::sortedOrder is stable; tie-break is ascending index.
    labelList order;
    Foam::sortedOrder(rem, order, typename UList<scalar>::greater(rem));

    const label left = targetSum - assigned;
    for (label k = 0; k < left; ++k)
    {
        ++out[order[k]];
    }

    return out;
}
}  // End anonymous namespace


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::balanceModels::distributed::distributed
(
    fvMesh& mesh,
    const dictionary& dict
)
:
    balanceModel(mesh, dict),
    distributionDictPtr_
    (
        new IOdictionary
        (
            IOobject
            (
                "decomposeParDict",
                mesh.time().system(),
                mesh.time(),
                IOobject::READ_IF_PRESENT,
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            )
        )
    )
{
    const labelList defaultWeights(UPstream::nProcs(), 1);

    // Non-destructive update: preserve any pre-existing entries in
    // decomposeParDict (top-level keys and other sibling entries inside
    // "coeffs"). Only insert/overwrite the "processorWeights" entry.
    dictionary& coeffsDict = distributionDictPtr_->subDictOrAdd("coeffs");
    coeffsDict.set("processorWeights", defaultWeights);

    read(dict);
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

bool Foam::balanceModels::distributed::read(const dictionary& dict)
{
    if (!balanceModel::read(dict))
    {
        return false;
    }

    return true;
}


bool Foam::balanceModels::distributed::balance(const scalarField& procWeights)
{
    if (debug)
    {
        Pout<< "[BEFORE BALANCE] Number of cells: " << mesh().nCells() << endl;
    }

    // Check if the size of procWeights matches nProcs
    if (procWeights.size() != UPstream::nProcs())
    {
        FatalErrorInFunction
            << "processorWeights size: " << procWeights.size()
            << ", does not match nProcs: " << UPstream::nProcs() << "."
            << exit(FatalError);
    }


    // Check if weights are valid.
    // procWeights is already a globally-replicated per-rank vector
    // (length nProcs, identical on every rank); use Field-local sum/min
    // here, NOT gSum/gMin which would erroneously multiply by nProcs.
    scalar sumW = sum(procWeights);
    scalar minW = Foam::min(procWeights);
    if (!std::isfinite(sumW) || sumW <= SMALL || minW <= SMALL)
    {
        FatalErrorInFunction
            << "Invalid processorWeights "
            << "(sum:" << sumW << ", min:" << minW << ")."
            << exit(FatalError);
    }


    // Update the internal decomposition dictionary with processor weights.
    // Non-destructive: preserve any pre-existing entries in decomposeParDict
    // (top-level keys and other sibling entries inside "coeffs"). Only
    // insert/overwrite the "processorWeights" entry.
    dictionary& coeffsDict = distributionDictPtr_->subDictOrAdd("coeffs");
    coeffsDict.set("processorWeights", transformToIntegers(procWeights));


    // Create decomposition model.
    //
    // Note: a fresh decompositionMethod is constructed on every balance()
    // call by design. Some derived methods (notably ptscotchDecomp) keep
    // a value-copy of the coefficients dictionary internally, so a cached
    // instance would freeze the processorWeights at first construction and
    // miss all subsequent updates from the imbalance metric. If a future
    // method is known to hold coeffsDict_ by const-reference only, this
    // could be cached as a member of distributed.
    auto decomposerPtr_ = decompositionMethod::New
    (
        *distributionDictPtr_,
        mesh().name()
    );


    // Create new decomposition distribution, new processor assignment per cell
    const labelList distribution
    (
        decomposerPtr_->decompose
        (
            mesh(),
            tmp<scalarField>::New()  // cell weights - redundant
        )
    );


    // Create mesh distribution engine
    fvMeshDistribute distributor(mesh());


    // Do actual sending/receiving of mesh
    autoPtr<mapDistributePolyMesh> map = distributor.distribute(distribution);

    if (isA<dynamicRefineFvMesh>(mesh()))
    {
        auto& refineMesh = dynamicCast<dynamicRefineFvMesh>(mesh());

        hexRef8& meshCutter = refineMesh.meshCutter();

        meshCutter.distribute(map());
    }

    // Update motion solver state (points0_ and zone-based pointIDs_)
    // after redistribution, if the mesh uses a motion solver.
    if (isA<dynamicMotionSolverFvMesh>(mesh()))
    {
        auto& dmsMesh = dynamicCast<dynamicMotionSolverFvMesh>(mesh());
        dmsMesh.distribute(map());
    }


    // Synchronize processor patch neighbour values for all registered fields.
    // Only coupled patches (processor/processorCyclic) need MPI exchange after
    // redistribution. Non-coupled patches must NOT be re-evaluated here as
    // some, e.g. fixedFluxPressure, require solver state not yet available.
    {
        fvMesh& m = mesh();

        auto syncCoupled = [](auto fieldPtrs)
        {
            for (auto* fPtr : fieldPtrs)
            {
                auto& bf = fPtr->boundaryFieldRef();
                const label startReq = Pstream::nRequests();
                forAll(bf, patchi)
                {
                    if (bf[patchi].coupled())
                        bf[patchi].initEvaluate(Pstream::defaultCommsType);
                }
                Pstream::waitRequests(startReq);
                forAll(bf, patchi)
                {
                    if (bf[patchi].coupled())
                        bf[patchi].evaluate(Pstream::defaultCommsType);
                }
            }
        };

        syncCoupled(m.lookupClass<volScalarField>());
        syncCoupled(m.lookupClass<volVectorField>());
        syncCoupled(m.lookupClass<volSphericalTensorField>());
        syncCoupled(m.lookupClass<volSymmTensorField>());
        syncCoupled(m.lookupClass<volTensorField>());

        // Surface fields (notably phi) carry processor-patch face values
        // that must also be exchanged after redistribution; otherwise the
        // first pressure-correction step sees stale fluxes on processor
        // patches.
        syncCoupled(m.lookupClass<surfaceScalarField>());
        syncCoupled(m.lookupClass<surfaceVectorField>());
        syncCoupled(m.lookupClass<surfaceSphericalTensorField>());
        syncCoupled(m.lookupClass<surfaceSymmTensorField>());
        syncCoupled(m.lookupClass<surfaceTensorField>());
    }

    if (debug)
    {
        Pout<< "[AFTER BALANCE] Number of cells: " << mesh().nCells() << endl;
    }

    return true;
}


// ************************************************************************* //
