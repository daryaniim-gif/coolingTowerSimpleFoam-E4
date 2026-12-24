{
    volScalarField Stw
    (
        IOobject("Stw", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh,
        dimensionedScalar("zero", dimTemperature/dimTime, 0.0)
    );

    // Pin Tw = Tw_in above the packing fill (y > 2.75 m) via strong relaxation
    const volVectorField& C = mesh.C();
    volScalarField pinSp
    (
        IOobject("pinSp", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh,
        dimensionedScalar("zero", inv(dimTime), 0.0)
    );
    volScalarField pinSu
    (
        IOobject("pinSu", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh,
        dimensionedScalar("zero", dimTemperature/dimTime, 0.0)
    );

    forAll(C, cellI)
    {
        if (fillMask[cellI] > 0.5)
        {
            const scalar qSens = LefVal*cpAVal*KaVal*(Tw[cellI] - T[cellI]);
            const scalar qLat  = SmEvap[cellI]*hfgVal;
            Stw[cellI] = -(qSens + qLat)/(GwVal*cpWVal);
        }
        else if (C[cellI].y() >= 2.749)
        {
            pinSp[cellI] = 1e4;
            pinSu[cellI] = 1e4*TwInVal;
        }
    }

    fvScalarMatrix TwEqn
    (
        fvm::div(phiW, Tw)
      + fvm::Sp(pinSp, Tw)
      ==
        Stw + pinSu
    );
    TwEqn.relax();
    TwEqn.solve();
    Tw.max(273.15);
    Tw.min(TwInVal);
}
