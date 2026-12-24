Info<< "Reading transport and tower properties\n" << endl;

IOdictionary towerProperties
(
    IOobject
    (
        "towerProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

const scalar P0Val(towerProperties.get<scalar>("P0"));
const scalar rho0Val(towerProperties.get<scalar>("rho0"));
const scalar cpAVal(towerProperties.get<scalar>("cp_a"));
const scalar cpWVal(towerProperties.get<scalar>("cp_w"));
const scalar hfgVal(towerProperties.get<scalar>("h_fg"));
const scalar DvVal(towerProperties.get<scalar>("D_v"));
const scalar SctVal(towerProperties.get<scalar>("Sc_t"));
const scalar YvRefVal(towerProperties.get<scalar>("YvRef"));
const scalar TwInVal(towerProperties.get<scalar>("Tw_in"));
const scalar GwVal(towerProperties.get<scalar>("G_w"));
const scalar KaVal(towerProperties.get<scalar>("K_a"));
const scalar LefVal(towerProperties.get<scalar>("Le_f"));
const scalar DfillVal(towerProperties.get<scalar>("D_fill"));
const scalar FfillVal(towerProperties.get<scalar>("F_fill"));
const bool tsActive(towerProperties.get<bool>("tsActive"));
const scalar DtsVal(towerProperties.get<scalar>("D_ts"));
const scalar FtsVal(towerProperties.get<scalar>("F_ts"));
const scalar CcondVal(towerProperties.get<scalar>("C_cond"));
const scalar hvTsVal(towerProperties.get<scalar>("h_v_ts"));
const scalar TtsVal(towerProperties.get<scalar>("T_ts"));

const dimensionedScalar P0("P0", dimPressure, P0Val);
const dimensionedScalar rho0("rho0", dimDensity, rho0Val);
const dimensionedScalar cpA("cpA", dimSpecificHeatCapacity, cpAVal);
const dimensionedScalar Dv("Dv", dimViscosity, DvVal);

volScalarField p_rgh
(
    IOobject("p_rgh", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
    mesh
);

volVectorField U
(
    IOobject("U", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
    mesh
);

volScalarField T
(
    IOobject("T", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
    mesh
);

volScalarField Yv
(
    IOobject("Yv", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
    mesh
);

volScalarField Tw
(
    IOobject("Tw", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
    mesh
);

#include "createPhi.H"

singlePhaseTransportModel laminarTransport(U, phi);
dimensionedScalar betaT("beta", dimless/dimTemperature, laminarTransport);
dimensionedScalar TRef("TRef", dimTemperature, laminarTransport);
dimensionedScalar Pr("Pr", dimless, laminarTransport);
dimensionedScalar Prt("Prt", dimless, laminarTransport);

autoPtr<incompressible::turbulenceModel> turbulence
(
    incompressible::turbulenceModel::New(U, phi, laminarTransport)
);

volScalarField rhok
(
    IOobject("rhok", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
    1.0 - betaT*(T - TRef) - 0.6078*(Yv - YvRefVal)
);

volScalarField alphat
(
    IOobject("alphat", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
    mesh
);

#include "readGravitationalAcceleration.H"
#include "readhRef.H"
#include "gh.H"

volScalarField p
(
    IOobject("p", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    p_rgh + rhok*gh
);

label pRefCell = 0;
scalar pRefValue = 0.0;
setRefCell(p, p_rgh, simple.dict(), pRefCell, pRefValue);
mesh.setFluxRequired(p_rgh.name());

// Zone indicator masks (fill_zone and ts_zone)
volScalarField fillMask
(
    IOobject("fillMask", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
    mesh,
    dimensionedScalar("zero", dimless, 0.0)
);
volScalarField tsMask
(
    IOobject("tsMask", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
    mesh,
    dimensionedScalar("zero", dimless, 0.0)
);

const label fillZoneID = mesh.cellZones().findZoneID("fill_zone");
if (fillZoneID != -1)
{
    for (const label cellI : mesh.cellZones()[fillZoneID])
    {
        fillMask[cellI] = 1.0;
    }
}
const label tsZoneID = mesh.cellZones().findZoneID("ts_zone");
if (tsZoneID != -1 && tsActive)
{
    for (const label cellI : mesh.cellZones()[tsZoneID])
    {
        tsMask[cellI] = 1.0;
    }
}

// Inclined downward water velocity aligned with 5.6 deg fill slope
const scalar slopeRad = 5.6 * constant::mathematical::pi / 180.0;
const vector uWaterDir(-std::sin(slopeRad), -std::cos(slopeRad), 0.0);
surfaceScalarField phiW
(
    IOobject("phiW", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
    fvc::interpolate(volVectorField("uW", mesh, dimensionedVector("uW", dimVelocity, uWaterDir))) & mesh.Sf()
);

// Source fields (written at endTime for post-processing)
volScalarField SmEvap
(
    IOobject("SmEvap", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    mesh,
    dimensionedScalar("zero", dimDensity/dimTime, 0.0)
);
volScalarField SmCond
(
    IOobject("SmCond", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    mesh,
    dimensionedScalar("zero", dimDensity/dimTime, 0.0)
);
volScalarField QtsField
(
    IOobject("QtsField", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    mesh,
    dimensionedScalar("zero", dimPower/dimVolume, 0.0)
);

volScalarField dragCoeff
(
    IOobject("dragCoeff", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
    mesh,
    dimensionedScalar("zero", inv(dimTime), 0.0)
);
