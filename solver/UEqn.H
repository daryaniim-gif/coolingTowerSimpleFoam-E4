// Update Darcy-Forchheimer porous resistance coefficient (s^-1)
{
    const volScalarField nuLam(laminarTransport.nu());
    const volScalarField magU(mag(U));
    forAll(dragCoeff, cellI)
    {
        scalar dVal = 0.0;
        if (fillMask[cellI] > 0.5)
        {
            dVal += nuLam[cellI]*DfillVal + 0.5*FfillVal*magU[cellI];
        }
        if (tsMask[cellI] > 0.5)
        {
            dVal += nuLam[cellI]*DtsVal + 0.5*FtsVal*magU[cellI];
        }
        dragCoeff[cellI] = dVal;
    }
}

tmp<fvVectorMatrix> tUEqn
(
    fvm::div(phi, U)
  + turbulence->divDevReff(U)
  + fvm::Sp(dragCoeff, U)
);
fvVectorMatrix& UEqn = tUEqn.ref();
UEqn.relax();

if (simple.momentumPredictor())
{
    solve
    (
        UEqn
      ==
        fvc::reconstruct
        (
            (
              - ghf*fvc::snGrad(rhok)
              - fvc::snGrad(p_rgh)
            )*mesh.magSf()
        )
    );
}
