# HRMFoam

**The Homogeneous Relaxation Model for OpenFOAM with Sigma-Y droplet model.**

Copyright 2006-2010 David Schmidt, Shiva Gopalakrishnan, Kshitij Neroorkar
University of Massachusetts Amherst

Repository maintainer: Dr Daniel Duke
Department of Mechanical & Aerospace Engineering
Monash University, Australia
 
This software is designed to work with ESI OpenFOAM (https://www.openfoam.com)

## License
This file is part of HRMFoam, which includes software from OpenFOAM.

OpenFOAM is free software; you can redistribute it and/or modify it
under the terms of the GNU General Public License as published by the
Free Software Foundation; either version 3 of the License, or (at your
option) any later version.

OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
for more details.

You should have received a copy of the GNU General Public License
along with OpenFOAM; if not, write to the Free Software Foundation,
Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

## Contents of this repository

### HRMFoam versions

#### HRMFoam\_ModelExpr

Fork of HRMFoam\_OFv25 created in Dec 2026. The new feature here is that the DZ coefficients (`alphaNonDimExp, pNonDimExp, theta_0, alphaFracMin`) and `pcritical` flag in `constant/thermophysicalProperties` have been removed and replaced with a user-defined mathematical expression `thetaExpr`so that the relaxation equation can be fully customised by the end user without recompiling HRMFoam.

All fields can be accessed in this function and macro variables can be used to keep the expression human-readable. They are parsed in order. A preprocessor macro will make substitutions for constants such as pCrit, SMALL, etc. that are not natively visible to the parser. A descriptive error appears if an invalid expression is provided in `thermophysicalProperties`. 

**Caveats on use of thetaExpr**

- The order in which equations are solved in the HRMFoam time loop does not change when you alter the thetaExpr, so you can risk stability issues if you make drastic changes to the variables used in thetaExpr.
- Bounding of variables (such as keeping alphaFrac above zero or avoiding division by zero) are responsibiltiy of the end user; a `max(var,SMALL)` function can be used for this purpose. See example below.
- If you fail to provide `thetaExpr` in `constant/thermophysicalProperties`, the high-pressure DZ correlation will be used by default (for future backward compatibility) and you will be warned about this at runtime.
- The flag `pcritical` is deprecated; the user must now specify how nonDimP is calculated explicitly in `thetaExpr` as per below.

**Example constant/thermophysicalProperties with thetaExpr**

```
/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  2412                                  |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/

FoamFile
{
    version         2.0;
    format          ascii;

    root            "";
    case            "";
    instance        "";
    local           "";

    class           dictionary;
    object          thermodynamicProperties;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// working fluid sound speeds (don't trust fluid.dat values)
aL              aL   		[ 0  1 -1  0  0  0  0] 1200.0;
aV              aV   		[ 0  1 -1  0  0  0  0] 300.0;

// working fluid properties for non-adiabatic cases
cpL             cpL 		[ 0 2 -2 -1 0  0  0  ] 4179.24; // from fluid.dat
cpV             cpV 		[ 0 2 -2 -1 0  0  0  ] 2060; // from internet

// bounding values for numerical stability
pMin            pMin 		[ 1 -1 -2  0  0  0  0]  1000;
theta_floor     theta_floor 	[0   0  1  0  0  0  0] 1.0E-6;
rhoMin          rhoMin 		[ 1 -3  0  0  0  0  0] 0.1;

// non-condensible gas (ie ambient or nucleated gas) properties
rhoNCgas        rhoNCgas 	[ 1 -3  0  0  0  0  0] 1.2;
Rgas            rhoNCgas 	[ 0 2 -2 -1 0  0  0  ] 287;
cpGas           cpGas 		[ 0 2 -2 -1 0  0  0  ] 1005;

// used to calculate NCgas temperature, defined as hDatum = h_working_fluid - Cp*TGas
// here h_working_fluid = 150000.00, for Tgas = 297K solve to find:
hDatum          hDatum 		[ 0 2 -2  0 0  0  0  ]  -148485;

// HRMFoam switches to turn features on and off.
compressible yes;

adiabatic   no; // set no to allow h field to evolve in time, yes to calc from h0.
thermModel   refprop;
lBoundRho    yes;
tracerON      no;

tracerNames
(
);

thetaCoeffs
{
    // Optional helper variables evaluated in order.
    // Solver will substitute automatically for constants such as Pcrit at runtime
    // This is the Downar-Zapolski 'High Pressure' correlation:
    variables
    (
        "alphaFracFloor = max(alphaFrac, SMALL);"
        "pNonDim = max(mag(pSat - p)/max(Pcrit - pSat, SMALL), VSMALL);"
        "theta_0 = 3.84e-7;"
        "alphaFracExp = -0.54;"
        "pNonDimExp = -1.76;"
    );

    // Theta expression (must evaluate to a scalar field with dimensions [0 0 1 0 0 0 0])
    expression "theta_0 * pow(alphaFracFloor, alphaFracExp) * pow(pNonDim, pNonDimExp)";
}

// ************************************************************************* //
```

#### HRMFoam_OFv25
HRMFoam source code for ESI OpenFOAM v25xx. 
Modified from previous version to account for API changes in fvPatchField.
Should be backward compatible with OFv24.

New features added:
* Dec 2026:
  - `sealWithStaticMesh` has a linear ramp-down to true zero, starting at `sealRampThreshold` over time `sealRampDuration`. These constants default to 0.01 and `slRelaxation` respectively, if not set in `sealConstants`. This prevents the implicit Euler ramping from never truly reaching zero.
  - `seal` field is read on restart if it exists, and the sealing continues rather than jumping to zero.
  - optional `writePsiSOS` flag in controlDict will calculate and write the isenthalpic sound speed (`Model.psi()^0.5`).
  - optional `alphaFracMin` in `constant/thermophysicalProperties` sets the floor on the alphaFrac used in the DZ-equation, which defaults to SMALL if not provided (for backward compatibility with older cases).
  - A new fork `HRMFoam_ModelExpr` which has all the improvements above and replaces the DZ coefficients in `constant/thermophysicalProperties`  with a user-defined mathematical expression

#### HRMFoam_OFv24
HRMFoam source code for ESI OpenFOAM v22xx up to v24xx.
DPS' original ported code, without the changes listed above.

#### Feature support
Both OFv24 and OFv25 currently supports:
- Sigma Y with URANS (k-Epsilon, k-Omega)
- Noncondensible gas transport
- LES, but not with Sigma Y.

Currently NOT supported
- Sigma Y with Large Eddy Simulation (Omega Eqn needs to be updated)

#### Old Versions
Older versions of HRMFoam are contained in the old_versions subdirectory.

#### HRMFoam_fe32

HRMFoam for foam-extend v3.2.
As used on LCRC Blues and Bebop clusters.
This version came from the SVN repo on Cod.

#### HRMFoam_fe32_LESStatic

HRMFoam for foam-extend v3.2, for use with static meshes.
Contains a rough LES implementation of the Omega eqn.
Writes psi2phase field out for calculating isenthalpic Mach number.
As used by DD on LCRC Bebop.

### Property table generators

#### GE_Flash_moleFrac

GEFlash isenthalphic flash evaporation property table generator for ethanol blends.
Writes out the ethanol mole fractions instead of thermal conductivity data.

#### generateTable

REFPROP simple (single component or ideal mixture) property table generator.

### Sample cases

Several test cases have been provided, in 2d and 3d geometries.
The 3d cases will take quite some time to run and will need multiple processors.

Git LFS is used to store the grids; to download these you will need to have git-lfs
installed, i.e. `apt-get install git-lfs` on Ubuntu or `brew install git-lfs` on MacOS.
Then run `git lfs install` once.

More information: https://git-lfs.com

#### 2d_r134a/Wedge_Throttle_laminar
Sample case for an axisymmetric wedge of a throttled flow of R-134a.
No turbulence model - minimal example.

#### 2d_r134a/Wedge_Throttle_kEps
Sample case for an axisymmetric wedge of a throttled flow of R-134a into air.
Uses k-Epsilon URANS but Sigma Y is disabled.

#### 2d_r134a/Wedge_Throttle_kEPS+SY
Sample case for an axisymmetric wedge of a throttled flow of R-134a into air.
Uses k-Epsilon URANS with Sigma Y enabled.

#### 2d_r134a/Wedge_Throttle_LES
Sample case for an axisymmetric wedge of a throttled flow of R-134a into air.
Uses WALE LES, which is technically inappropriate for a 2D geometry but this serves as a technical demonstration that WALE LES works with HRMFoam.
Sigma Y is disabled, and is currently not supported with LES.

#### 3d_water/3d_flashingHotWaterNozzle 
A 3d snappyHexMesh generated simulation for flashing hot water into 1 bar ambient pressure through an 0.4x1.0mm nozzle.
Based on Ankit Rawat's PhD experiment.

#### 3d_water/3d_mobyDick
A 3d snappyHexMesh generated simulation for flash evaporation/cavitation of water from ~1.38 bar at ~80C into a partial vacuum in a narrow pipe,
simulating the 'Moby Dick' experiments of Reocreux et al. Based on James Puli's PhD experiments.

#### 2d\_water/steamNozzle
A 2D submerged steam nozzle, which uses the improved sealConstants and the new thetaExpr form of thermophysicalProperties. The case is in development and may be numerically unstable.

#### 2d\_water/mobyDick\_JP
A 2D expanding pipe with flashing water flow at low pressure. This case uses time-ramping for the initial conditions rather than the seal. 
## References

If you use HRMFoam in academic research, please cite one or more of the following as appropriate:

- D. Schmidt, M. Corradini, and C. Rutland, “A Two-Dimensional, Non-Equilibrium Model of Flashing Nozzle Flow,” inProc. of 3rd ASME/JSME Joint Fluids Engineering Conference, FEDSM, 1999.

For HRMFoam with Sigma-Y and/or noncondensible gas;

- Rachakonda, S. K., Wang, Y., Jr, R. O. G., Moulai, M., Baldwin, E., Zhang, G., Parrish, S., Diwakar, R., Kuo, T.-W. & Schmidt, D. P. A computational approach to predict external spray characteristics for flashing and cavitating nozzles. International Journal of Multiphase Flow 106, 21–33 (2018).

For HRMFoam with generateTable;

- Neroorkar, K., Shields, B., Grover, R.O., Torres, A.P.,Schmidt, D., “Application of the Homogeneous Relaxation Model to Simulating Cavitating Flow of a Diesel Fuel”, SAE Paper 2012-01-1269, 2012.
- Huber, M. L., Lemmon, E. W., Bell, I. H. & McLinden, M. O. The NIST REFPROP Database for Highly Accurate Properties of Industrially Important Fluids. Ind. Eng. Chem. Res. 61, 15449–15472 (2022).

For HRMFoam with GEFlash;

- Neroorkar, K., “Modeling of Flash Boiling Flows in Injectors with Gasoline-Ethanol Fuel Blends”. PhD thesis,The University of Massachusetts-Amherst, 2011.

For OpenFOAM generally;

- Weller, H., Tabor, G., Jasak, H., and Fureby, C., “Atensorial approach to computational continuum mechanicsusing object-oriented techniques”, Computers in Physics,vol. 12, no. 6, pp. 620–631, 1998.

Other HRMFoam references;

- Schmidt, D., Gopalakrishnan, S., and Jasak, H.,“Multidimensional Simulation of Thermal Non-Equilibrium Channel Flow,” Intl. J. of Multiphase Flow,vol. 36, pp. 284–292, 2010.
- Gopalakrishnan, S. & Schmidt, D. P. A Computational Study of Flashing Flow in Fuel Injector Nozzles. SAE paper 2008-01–0141, (2008).
- Schmidt, D. P., “Cavitation in Diesel Fuel InjectorNozzles”. PhD thesis, The University of Wisconsin-Madison, 1997.

The Homogeneous Relaxation theory and useful historical data;

- Downar-Zapolski, P., Bilicki, Z., Bolle, L. & Franco, J. The non-equilibrium relaxation model for one-dimensional flashing liquid flow. Int J Multiphas Flow 22, 473–483 (1996).
- Zwart, P.J., Gerber, A.G., and Belamri, T., “A Two-PhaseFlow Model for Predicting Cavitation Dynamics”, In FifthInternational Conference on Multiphase Flow,Yokohama, Japan, 2004.
- M. Reocreux, Contribution a letude des debits critiques en ecoulement diphasique eau-vapeur. PhD thesis, UniversiteScientifique et Medicale de Grenoble, France, 1974.
- E. Winklhofer, E. Kull, E. Kelz, and A. Morozov, “Comprehensive hydraulic and flow field documentation in model throttleexperiments under cavitation conditions,” 17th Annual Conference on Liquid Atomization and Spray Systems, Zurich,Switzerland, September 2001, 2001. 
- Downar-Zapolski, P., Bilicki, Z., Bolle, L., and Franco,F., “The Non-Equilibrium Relaxation Model for One-Dimensional Flashing Liquid Flow,” 3rd ASME/JSMEJoint Fluids Engineering Conference, vol. 208, no. 616,1999.
