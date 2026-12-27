Info << "Reading thermophysicalProperties\n" << endl;

IOdictionary thermophysicalProperties(IOobject("thermophysicalProperties",
                                               runTime.constant(), mesh,
                                               IOobject::MUST_READ,
                                               IOobject::NO_WRITE));

// dimensionedScalar theta_0("theta_0", thermophysicalProperties);

// variables required for the D-Zcorrelation
dimensionedScalar theta_0(dimensionedScalar::getOrDefault(
    "theta_0", thermophysicalProperties, dimensionSet(0, 0, 1, 0, 0, 0, 0),
    3.84e-7)  // DZ Hi-P correlation
);

if (!thermophysicalProperties.found("theta_0")) {
  WarningInFunction << "Entry 'theta_0' not found in "
                    << thermophysicalProperties.name()
                    << "; using default value " << theta_0.value() << nl
                    << endl;
}

dimensionedScalar alphaFracExp(dimensionedScalar::getOrDefault(
    "alphaFracExp", thermophysicalProperties, -0.54)  // DZ Hi-P correlation
);

if (!thermophysicalProperties.found("alphaFracExp")) {
  WarningInFunction << "Entry 'alphaFracExp' not found in "
                    << thermophysicalProperties.name()
                    << "; using default value " << alphaFracExp.value() << nl
                    << endl;
}

dimensionedScalar alphaFracMin(dimensionedScalar::getOrDefault(
    "alphaFracMin", thermophysicalProperties, SMALL)  // HRMFoam original
);

if (!thermophysicalProperties.found("alphaFracMin")) {
  WarningInFunction << "Entry 'alphaFracMin' not found in "
                    << thermophysicalProperties.name()
                    << "; using default value " << alphaFracMin.value() << nl
                    << endl;
}

dimensionedScalar pNonDimExp(dimensionedScalar::getOrDefault(
    "pNonDimExp", thermophysicalProperties, -1.76)  // DZ Hi-P correlation
);

if (!thermophysicalProperties.found("pNonDimExp")) {
  WarningInFunction << "Entry 'pNonDimExp' not found in "
                    << thermophysicalProperties.name()
                    << "; using default value " << pNonDimExp.value() << nl
                    << endl;
}

// if pcritical is yes, then the value will be read in from the fluid.dat
Switch pcritical =
    thermophysicalProperties.lookupOrDefault<Switch>("pcritical", true);
if (!thermophysicalProperties.found("pcritical")) {
  WarningInFunction << "Entry 'pcritical' not found in "
                    << thermophysicalProperties.name()
                    << "; using default value " << pcritical << nl << endl;
}

Switch tracerON("no");
tracerON.readIfPresent("tracerON", thermophysicalProperties);

wordList tracerNames(thermophysicalProperties.lookup("tracerNames"));

// if adiabatic is yes, the enthalpy equation if not solved
Switch adiabatic(thermophysicalProperties.lookup("adiabatic"));

// if lBoundRho is yes, the density will be corrected using the mass conserving
// procedure, see lBoundRho.H
// otherwise just max(rho,rhoMin) will be used
Switch lBoundRho("lBoundRho", thermophysicalProperties);

// done with variables required for D-Z correlation
dimensionedScalar theta_floor("theta_floor", thermophysicalProperties);

dimensionedScalar rhoMin("rhoMin", thermophysicalProperties);

Switch compressible(thermophysicalProperties.lookup("compressible"));

dimensionedScalar cpL("cpL", dimSpecificHeatCapacity, VGREAT);

dimensionedScalar cpV("cpV", dimSpecificHeatCapacity, VGREAT);

if (!adiabatic) {
  // hardcode cpL cpV, for now -> move these to reading from fluid.dat when not
  // garbage
  Info << "Enthalpy equation activated (not adiabatic).  Requiring cpL and cpV "
          "inputs. \n";

  cpL.read(thermophysicalProperties);

  cpV.read(thermophysicalProperties);
}

dimensionedScalar cpGas("cpGas", thermophysicalProperties);
