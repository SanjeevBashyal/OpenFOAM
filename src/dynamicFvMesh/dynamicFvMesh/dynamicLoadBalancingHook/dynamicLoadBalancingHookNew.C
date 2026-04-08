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

#include "dynamicLoadBalancingHook.H"
#include "IOdictionary.H"
#include "fvMesh.H"
#include "dlLibraryTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::dynamicLoadBalancingHook>
Foam::dynamicLoadBalancingHook::New(fvMesh& mesh)
{
    IOobject dictHeader
    (
        "dynamicLoadBalanceDict",
        mesh.time().constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        IOobject::NO_REGISTER
    );

    if (!returnReduceOr(dictHeader.typeHeaderOk<IOdictionary>(false, false)))
    {
        return nullptr;
    }

    IOdictionary dict(dictHeader);

    if (!dict.getOrDefault<bool>("active", true))
    {
        return nullptr;
    }

    dictionary hookDict(dict);
    const word hookType
    (
        hookDict.getOrDefault<word>("type", "dynamicLoadBalancer")
    );
    hookDict.set("type", hookType);

    mesh.time().libs().open("libs", hookDict, true);

    if (hookType == "dynamicLoadBalancer")
    {
        mesh.time().libs().open
        (
            {dlLibraryTable::fullname("dynamicLoadBalancing")},
            true
        );
    }

    Info<< "Selecting dynamic-load-balancing hook " << hookType << endl;

    if (!dictionaryConstructorTablePtr_)
    {
        FatalErrorInFunction
            << "dynamicLoadBalancingHook table is empty" << exit(FatalError);
    }

    auto* ctorPtr = dictionaryConstructorTable(hookType);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            hookDict,
            "type",
            hookType,
            *dictionaryConstructorTablePtr_
        ) << exit(FatalIOError);
    }

    return autoPtr<dynamicLoadBalancingHook>(ctorPtr(mesh, hookDict));
}


// ************************************************************************* //
