{
    alphat = turbulence->nut()/Prt;
    alphat.correctBoundaryConditions();
    volScalarField alphaEff("alphaEff", turbulence->nu()/Pr + alphat);

    volScalarField ShTotal
    (
        IOobject("ShTotal", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh,
        dimensionedScalar("zero", dimTemperature/dimTime, 0.0)
    );

    forAll(ShTotal, cellI)
    {
        QtsField[cellI] = 0.0;
        scalar qNet = 0.0;
        if (fillMask[cellI] > 0.5)
        {
            qNet += LefVal*cpAVal*KaVal*(Tw[cellI] - T[cellI]);
        }
        if (tsMask[cellI] > 0.5)
        {
            const scalar qTs = hvTsVal*Foam::max(T[cellI] - TtsVal, 0.0);
            QtsField[cellI] = qTs;
            qNet += SmCond[cellI]*hfgVal - qTs;
        }
        ShTotal[cellI] = qNet/(rho0Val*cpAVal);
    }

    fvScalarMatrix TEqn
    (
        fvm::div(phi, T)
      - fvm::laplacian(alphaEff, T)
      ==
        ShTotal
    );
    TEqn.relax();
    TEqn.solve();
    T.max(250.0);
    T.min(350.0);

    rhok = 1.0 - betaT*(T - TRef) - 0.6078*(Yv - YvRefVal);
}
