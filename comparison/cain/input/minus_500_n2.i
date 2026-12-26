! Repeated Compton scattering in a focused laser pulse: arXiv:2507.06791's beam and laser, 0.8 J, 1 ps, 14 mrad.
ALLOCATE MP=3000000;
SET photon=1, electron=2, ee=500D9, mm=1D-3, gamma=ee/Emass, omegal=1.26120984,
 lambar=Hbarc/omegal, laserwl=2*Pi*lambar, rl=0.1*mm, sigt=0.3*mm, sigz=0.05*mm, powerd=8D21,
 xisq=powerd*4*Pi*1D-7*Cvel*(lambar/Emass)^2, x0=4*omegal*ee/Emass^2;
SET Rand=101101;
BEAM RIGHT, KIND=electron, NP=200000, AN=4D9, E0=ee, TXYS=(0,0,0,0), BETA=(2*mm,0.1*mm), GCUTT=2.5,
 EMIT=(1.5D-6/gamma,1D-7/gamma), SIGT=sigz, SPIN=(0,0,0.8);
LASER LEFT, WAVEL=laserwl, POWERD=powerd, TXYS=(0,0,0,0), E3=(0,-Sin(0.014),-Cos(0.014)), E1=(1,0,0),
 RAYLEIGH=(rl,rl), SIGT=sigt, GCUTT=2.5, STOKES=(0,-1,0);
LASERQED COMPTON, CIRCULARPOL, NPH=2, XIMAX=1.05*Sqrt(xisq), LAMBDAMAX=1.05*x0, NY=100, NXI=60, NLAMBDA=100;
FLAG OFF ECHO;
SET tt=2.5*(sigt+sigz)/2+sigz;
PUSH Time=(-tt,tt,400);
ENDPUSH;
WRITE BEAM, SELECT=(Kind==1||Kind==2), FILE='minus_500_n2.dat';
STOP;
END;
