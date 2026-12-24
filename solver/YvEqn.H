{
    // Update evaporation & condensation mass sources (kg/(m^3.s))
    forAll(SmEvap, cellI)
    {
        SmEvap[cellI] = 0.0;
        SmCond[cellI] = 0.0;

        if (fillMask[cellI] > 0.5)
        {
            const scalar Tc = Tw[cellI] - 273.15;
            const scalar psat = 610.94*std::exp(17.625*Tc/(Tc + 243.04));
            const scalar xv = Foam::min(psat/P0Val, 0.95);
            const scalar YsatW = (xv*18.01528)/(xv*18.01528 + (1.0 - xv)*28.9647);
            SmEvap[cellI] = KaVal*Foam::max(YsatW - Yv[cellI], 0.0);
        }

        if (tsMask[cellI] > 0.5)
        {
            const scalar Tc = T[cellI] - 273.15;
            const scalar psat = 610.94*std::exp(17.625*Tc/(Tc + 243.04));
            const scalar xv = Foam::min(psat/P0Val, 0.95);
            const scalar YsatA = (xv*18.01528)/(xv*18.01528 + (1.0 - xv)*28.9647);
            SmCond[cellI] = CcondVal*rho0Val*Foam::max(Yv[cellI] - YsatA, 0.0);
        }
    }

    volScalarField Deff("Deff", Dv + turbulence->nut()/SctVal);

    fvScalarMatrix YvEqn
    (
        fvm::div(phi, Yv)
      - fvm::laplacian(Deff, Yv)
      ==
        (SmEvap - SmCond)/rho0
    );
    YvEqn.relax();
    YvEqn.solve();
    Yv.max(0.0);
    Yv.min(0.25);
}
