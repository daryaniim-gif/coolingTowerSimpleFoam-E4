#include "fvCFD.H"
#include "singlePhaseTransportModel.H"
#include "turbulentTransportModel.H"
#include "simpleControl.H"

int main(int argc, char *argv[])
{
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"

    simpleControl simple(mesh);

    #include "createFields.H"
    #include "initContinuityErrs.H"

    Info<< "\nStarting coolingTowerSimpleFoam steady-state loop\n" << endl;

    const scalar zDepth = mesh.bounds().span().z();

    while (simple.loop())
    {
        Info<< "Time = " << runTime.timeName() << nl << endl;

        #include "UEqn.H"
        #include "pEqn.H"
        #include "YvEqn.H"
        #include "TEqn.H"
        #include "TwEqn.H"

        turbulence->correct();

        if (runTime.timeIndex() % 50 == 0 || runTime.writeTime())
        {
            const scalarField& V = mesh.V();
            const scalar mEvap2D = gSum(SmEvap.primitiveField()*V)/zDepth;
            const scalar mCond2D = gSum(SmCond.primitiveField()*V)/zDepth;
            const scalar Qts2D   = gSum(QtsField.primitiveField()*V)/(zDepth*1000.0);
            const scalar recPct  = (mEvap2D > 1e-12) ? (100.0*mCond2D/mEvap2D) : 0.0;

            // Sample Tw_out at bottom of packing fill (y ~ 0.35 m, x in [1.10, 2.35] m)
            scalar twSum = 0.0, wSum = 0.0;
            const volVectorField& C = mesh.C();
            forAll(C, cellI)
            {
                if (fillMask[cellI] > 0.5 && C[cellI].y() < 0.40)
                {
                    twSum += Tw[cellI]*V[cellI];
                    wSum  += V[cellI];
                }
            }
            const scalar TwOut = (wSum > 1e-12) ? (twSum/wSum) : TwInVal;

            Info<< "SUMMARY_METRICS: iter=" << runTime.timeIndex()
                << " Tw_out_K=" << TwOut
                << " Range_K=" << (TwInVal - TwOut)
                << " mEvap_2D=" << mEvap2D
                << " mCond_2D=" << mCond2D
                << " Rec_pct=" << recPct
                << " Qts_kW=" << Qts2D << endl;
        }

        runTime.write();
    }

    Info<< "Execution complete.\n" << endl;
    return 0;
}
