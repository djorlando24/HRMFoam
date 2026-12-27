if (haveSeal)
{

  const scalar timeValue = U.db().time().timeOutputValue();

  if(!sealWithStaticMesh)
      Info << "Interpolated lift profile value = " << profileTable(timeValue) << endl;


  // set the equilibrium value

  volScalarField eqSeal(seal) ;  // an easy construction

  // variables for handling the switchover from implicit Euler to linear ramping of seal
  const scalar dt = runTime.deltaTValue();
  static bool sealLinearRampActive = false;
  static scalar sealRampElapsed = 0.0;
  static volScalarField sealRampStart // keeps track of whether 'seal' is in its exponential or linear ramping state.
  (
      IOobject
      (
          "sealRampStart",
          runTime.timeName(),
          mesh,
          IOobject::NO_READ,
          IOobject::NO_WRITE
      ),
      seal
  );

  if ( dimensionedScalar("triggerDisp",dimensionSet(0,0,0,0,0,0,0),profileTable(timeValue))<triggerDisp )
  {
    Info <<"Activating sealing" << endl;

    forAll(mesh.C(), celli) // for all mesh cell centres
	{

	  if( bb.containsInside(mesh.C()[celli]) )
	    {
              eqSeal.primitiveFieldRef()[celli] = 1.0;
	    }
          else
        {
              eqSeal.primitiveFieldRef()[celli] = 0.0;
        }
	}


  }
  else // lift too high-- not in the time period when squish should be activated
  {

      eqSeal = 0.0 ;

  } // end of test whether we are at such low lift, that squish should be activeted

  // DD replaced implicit Euler relaxation with hybrid Euler/Linear ramping so it truly hits zero
  /*seal =  ( seal + eqSeal * runTime.deltaT()/slRelaxation )
            /
            (     1  + runTime.deltaT()/slRelaxation )  ;*/
  
  if (sealWithStaticMesh && (gMax(eqSeal) <= SMALL))
  {
      const scalar maxSeal = gMax(seal);

      //Info << "maxSeal=" << maxSeal << ", sealLinearRampActive=" << sealLinearRampActive << ", sealRampThreshold=" << sealRampThreshold << endl;
      if (!sealLinearRampActive && (maxSeal > SMALL) && (maxSeal <= sealRampThreshold))
      {
          sealLinearRampActive = true;
          sealRampElapsed = 0.0;
          sealRampStart = seal;
      }

      if (sealLinearRampActive)
      {
          sealRampElapsed += dt;
          const scalar rampDuration = max(sealRampDuration, VSMALL);
          const scalar frac = max(scalar(0.0), scalar(1.0) - sealRampElapsed / rampDuration);

          seal = sealRampStart * frac;
          //Info <<"Sealing in linear ramp" << endl;

          if (frac <= SMALL || gMax(seal) <= SMALL)
          {
              seal = dimensionedScalar("zero", seal.dimensions(), 0.0);
              sealLinearRampActive = false;
              sealRampElapsed = 0.0;
          }
      }
      else
      {
          seal =
              (seal + eqSeal * runTime.deltaT() / slRelaxation)
            / (1.0 + runTime.deltaT() / slRelaxation);
      }
  }
  else
  {
      // Reset ramp latch if sealing is re-enabled or not using static-mesh mode
      sealLinearRampActive = false;
      sealRampElapsed = 0.0;

      seal =
          (seal + eqSeal * runTime.deltaT() / slRelaxation)
        / (1.0 + runTime.deltaT() / slRelaxation);
  }

}
