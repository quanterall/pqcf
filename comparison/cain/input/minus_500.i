! Linear Compton scattering of a 500 GeV electron beam on a wide laser pulse, head-on; photons of the first scattering only.
ALLOCATE MP=6000000;
SET photon=1, electron=2, ee=500D9, mm=1D-3, gamma=ee/Emass, omegal=1.26120984,
 lambar=Hbarc/omegal, laserwl=2*Pi*lambar, rl=100*mm, sigt=0.3*mm, sigz=0.05*mm, powerd=1D21;
SET Rand=11000033;
BEAM RIGHT, KIND=electron, NP=2000000, AN=4D9, E0=ee, TXYS=(0,0,0,0), BETA=(2*mm,0.1*mm), GCUTT=2.5,
 EMIT=(1.9D-6/gamma,1D-7/gamma), SIGT=sigz, SPIN=(0,0,0.8);
LASER LEFT, WAVEL=laserwl, POWERD=powerd, TXYS=(0,0,0,0), E3=(0,0,-1), E1=(1,0,0),
 RAYLEIGH=(rl,rl), SIGT=sigt, GCUTT=2.5, STOKES=(0,-1,0);
LASERQED COMPTON, NPH=0;
FLAG OFF ECHO;
SET tt=2.5*(sigt+sigz)/2+sigz;
PUSH Time=(-tt,tt,200);
ENDPUSH;
WRITE BEAM, SELECT=(Kind==1 && Gen==2), FILE='minus_500.dat';
STOP;
END;
