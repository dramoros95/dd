      SUBROUTINE COULFG ( RHO,ETA,MINL,MAXL,FC,FCP,GC,GCP,ACCUR, IRET )
C
C     Computes regular and irregular Coulomb wavefunctions.
C
C       this subroutine returns the regular and irregular Coulomb
C     wavefunctions and their derivatives for specific values of
C     ETA and RHO and for a range of l's.  The range of l's (orbital
C     angular momentum) need not begin at l = 0 and, in general,
C     it will be less time consuming to request only those l's
C     that are actually desired.  The conventions of Abramowitz
C     and Stegun (Handbook of Mathematical Functions) are used.
C
C       This subroutine is an adaptation of the Manchester subroutine
C     of the same name (but slightly different argument list) that
C     was published in Computer Physics Communications 8, 377 (1974).
C     by Barnett, Feng, Steed and Goldfarb.  The continued fractions
C     introduced in that article are used in the range RHO >
C     RHO(turn) but completely different procedures are used
C     for RHO < RHO(turn).  The new procedures allow results
C     for RHO < RHO(turn) of accuracy comparable to those for
C     RHO > RHO(turn) in comparable time.
C
C       One of the continued fractions is not convergent for very
C     small RHO and thus this routine will find only f and f' for
C     RHO < .005.  In addition the routine becomes rather slow for
C     RHO < .1.  for very large RHO ( >> 1000 ), another continued
C     fraction converges very slowly and the subroutine will fail
C     to converge in the maximum allowed number of iterations for
C     RHO > 9500 with the exception that larger RHO are possible
C     if ETA is near RHO/2.
C
C       aside from the above limitations, the subroutine has a very
C     large range of ETA,  RHO, and l for which it will return
C     reliable values in reasonable times.  it has been tested for
C     -2000 < ETA < 5000,  1e-6 < RHO < 10000;  0 < l < 1000 .
C     the tests consisted of comparasons to existing routines to
C     locate coding errors and of comparasons to quadruple precision
C     results to determine the numerical stability of the algorithms.
C     however, no verification of the correctness of g or g' for
C     ETA < 0 has been made.
C
C
C     arguments (all floating point arguments are double precision) -
C
C     RHO - the value of the radial coordinate at which f, f', g, and
C           g' are desired.  0 < RHO < 9500 is required.  if
C           RHO < .005, only f and f' will be found.
C
C     ETA - the value of the charge parameter to be used.  the routine
C           has been tested for -2000 < ETA < 5000.  ETA = 0 will
C           result in the computation of the spherical bessel
C           functions times RHO.
C
C     minl - the minimum value of l for which the functions are desired.
C     maxl - the maximum value of l.
C
C     FC, FCP, GC, and GCP - these one dimensional arrays will be
C           set to the computed values of f, f', g, and g' respectively.
C           each array must be of length at least maxl+1 and will
C           be set as
C             array(l+1) = function(l)   minl =< l =< maxl .
C           depending on ETA and RHO, the first minl elements of
C           each array may be used for intermediate computations and
C           their values are not predictable upon exit from coulfg.
C
C     ACCUR - the desired accuracy of convergence of the continued
C          fractions and other series.  in general this will be
C          the relative accuracy of the final values except near
C          a zero of one of the functions.  ACCUR should be in
C          the range
C              1e-6 < ACCUR < 1e-15 ,
C          if it is not, one of the above two values will be used.
C
C     IRET - this integer is set to a return code to indicate that
C          coulfg was successful or the reason for failure:
C        0 - all o.k.; all functions found.
C        1 - some o.k., those for higher l's have under/over-flowed
C        2 - RHO < .005; only f, f' were computed.
C        3 - RHO < .005; only f, f' were computed and some of them
C                        underflowed.
C        4 - all will under/over-flow; no results defined.
C        5 - failed to avoid divide by zero in f'/f loop
C        6 - nonconvergence of r
C        7 - nonconvergence of p + iq
C        8 - nonconvergence of maclauren series
C        9 - nonconvergence of the taylor series about RHO = 2*ETA
C     IRET's of 5 to 9 should be reported to steve pieper ( x4523 )
C
C       the following table gives sample execution times on the
C     /75 and /195.  times are for ACCUR = 1d-14 and for
C     minl = maxl = 0.  in general execution time is weakly dependant
C     on ACCUR and minl.  if maxl > minl, the times required for
C     each additional l are approximatley 0.01 millisec on the /195
C     and 0.15 millisec on the /75.  times for ETA < 0 are comparable to
C     to those for !ETA!.  the final column of the table gives
C     the number of bits lost due to round off and truncation
C     errors and indicates the maximum precision possible on a
C     given machine.  the /360 and /370 have 56 bits of precision
C     (16.8 decimal places) and each 3.3 bits lost represents
C     one decimal place lost.
C
C      ETA    RHO     time in milliseconds    bits lost
C                       /195      /75
C
C        0.      .01     .15       1.2            3
C        0.     1.       .13       1.2            3
C        0.   100.      1.0       11.            11
C        0.  1000.      7.6       81.
C        1.      .1     5.4       81.             9
C        1.     1.      1.0       12.5            8
C        1.    10.       .33       3.7            3
C        1.   100.      1.1       11.
C         1.  1000.      8.1       81.
C       10.     1.      1.5       20.             6
C       10.    10.       .8        8.3            6
C      100.    75.      1.9       21.            10
C      100.   100.      2.0       21.            10
C      100.  1000.      7.3       74.            13
C     1000.  5000.     29.       385.            16
C
C
C     may 23, 1976 - revised version by s. pieper.
C     nov 19, 1976 - fix choice of root for RHO << ETA, ETA > 10
C
C
      IMPLICIT REAL*8 (A-H,O-Z)
      LOGICAL FRSTSW
      DIMENSION FC(1),FCP(1),GC(1),GCP(1),
     1   IVERYB(1)
C
C     vrybig is the result of an overflow
C     big is representative of max number, small is its inverse
C     smalln is  log(small)  (must be accurate)
C     precis is about  100*(machine precision)
C     precln is  > -!log(machine precision)!
C     prert3 is like the cuberoot of the machine precision
      DATA PRERT3 / 2.D-5 /,  PRECIS / 1.D-13 /,  PRECLN /32.2 /
      DATA PI / 3.1415926535897932/
     1    ,BIG/1.D+70/,SMALL/1.D-70/
     2    ,SMALLN/-6.90775527898213705D+2/
C
C     coulomb wavefunctions calculated at RHO = RHO by the
C     continued-fraction method of steed   minl,maxl are actual l-values
C     see barnett feng steed and goldfarb computer physics common 1974
C
C
C     here we limit accuracy to reasonable values for the machine
C
      ACC  = ACCUR
      ACC = DMAX1( ACC, PRECIS )
      ACC = DMIN1( ACC, PRERT3 )
C
      LMAX = MAXL
      LMIN = MINL
      LMIN1= LMIN + 1
      XLL1 = LMIN*LMIN1
      ETA2 = ETA*ETA
C
C     determin which region we are in
C
C     for RHO < .45, q of p+iq is poorly determined so we don't use it.
C     except that for large negative ETA the maclauren series also
C     has problems
C
      IF ( RHO .GT. .45D0 )  GO TO 20
      IF ( ETA .GE. 0 )  GO TO 10
      IF ( -ETA*RHO .GT. 7 )  GO TO 20
C
C     for RHO < .005, we only return f and f' since the p+iq recursion
C     is very slowly convergent  ( for very small ETA it is possible
C     to go to smaller RHO ( RHO > 1e+4*ETA )  but we ignor that here.
C
 10   IF ( RHO .GT. .005D0 )  GO TO 60
      IGOTO = 5
      GO TO 70
C
 20   TURN = ETA + SQRT(ETA2 + XLL1)
      IGOTO = 1
      IF ( RHO .GE. TURN-1.D-4 )  GO TO 100
C
C     we are inside the turning point for minl, can we get outside
C     of it by reducing minl. (this is always possible for
C     ETA < 0).
C
      IF ( RHO .LT. ETA+ABS(ETA) )  GO TO 60
C
C     yes, do so - this is the same as  RHO > RHO(turn)  except
C     we generate some extra f(l), g(l) for  l < minl
C
      LMIN = .5*( SQRT(1+4*((RHO-ETA)**2-ETA2)) - 1 )
      LMIN1 = LMIN + 1
      GO TO 80
C
C     must use a different method to suppliment the bad i q
C     value.  always start with lmin = 0 for simplicity.
C
C     note only ETA > 0 gets to here ( except when RHO < .45 )
C
 60   IGOTO = 2
 70   LMIN = 0
      LMIN1 = 1
      IF ( ETA .LT. 10  .OR.  RHO .LE. ETA )  GO TO 80
      IGOTO = 3
C
 80   XLL1 = LMIN*LMIN1
C
C     here we compute  f'/f  for l = maxl
C     we then recurse down to lmin to generate the unnormalized f's
C     this section is used for all RHO.
C
 100  PL   = LMAX + 1
      RHOUSE = RHO
 105  PLSAVE = PL
 110  FRSTSW = .TRUE.
C     continued fraction for  r = fp(maxl)/f(maxl)
      R  = ETA/PL + PL/RHOUSE
      DQ  = (ETA*RHOUSE)*2.0 + 6*PL**2
      DR = 12*PL + 6
      DEL = 0.0
      D   = 0.0
      F   = 1.0
      X   = (PL*PL - PL + (ETA*RHOUSE))*(2.0*PL - 1.0)
      AI = RHOUSE*PL**2
      DI = (2*PL+1)*RHOUSE
C
C     loop and converge on r
C
      DO 139  I = 1, 100000
      H = (AI + RHOUSE*ETA2)*(RHOUSE - AI)
      X   = X + DQ
      D = D*H + X
C
C     if we pass near a zero of the divisor, start over at
C     larger lmax
C
        IF ( ABS(D) .GT. PRERT3*ABS(DR) )  GO TO 130
       PL = PL + 1
       IF ( PL .LT. PLSAVE+10 )  GO TO 110
       IRET = 5
        RETURN
C
 130     D = 1/D
         DQ = DQ + DR
       DR = DR + 12
       AI = AI + DI
       DI = DI + 2*RHOUSE
       DEL =  DEL*(D*X - 1.0)
       IF (FRSTSW) DEL = -RHOUSE*(PL*PL + ETA2)*(PL + 1.0)*D/PL
        FRSTSW = .FALSE.
        R  = R + DEL
      IF(D.LT.0.0) F = -F
      IF ( ABS(DEL) .LT. ABS(R*ACC) )  GO TO 140
 139  CONTINUE
      IRET = 6
      RETURN
C
C     r has converged;  did we increase lmax
C
 140  IF ( PL .EQ. PLSAVE )  GO TO 160
C
C     recurse down on r to lmax
C     here the only part of f that is of interest is the sign
C
      PL = PL-1
 150     D = ETA/PL + PL/RHOUSE
      F = (R+D)*F
      R = D - (1+ETA2/PL**2)/(R+D)
      PL = PL - 1
      IF ( PL .GT. PLSAVE )  GO TO 150
C
C     now have r(lmax, RHO) or if igoto=4, r(lmin, 2*ETA)
C
 160  IF ( IGOTO .EQ. 4 )  GO TO 210
      FC (LMAX+1) = F
      FCP(LMAX+1) = F*R
      IF( LMAX.EQ.LMIN) GO TO 200
C     downward recursion to lmin for f and fp, arrays GC,GCP are storage
      L  = LMAX
      PL = LMAX
      AR = 1/RHO
      DO 189 LP  = LMIN1,LMAX
         GC (L+1) = ETA/PL + PL*AR
       GCP(L+1) = SQRT( (ETA/PL)**2 + 1 )
      FC (L)   = (GC(L+1)*FC(L+1) + FCP(L+1))/GCP(L+1)
        FCP(L)   =  GC(L+1)*FC(L)   - GCP(L+1)*FC(L+1)
      PL = PL - 1
      L  = L - 1
C
C     if we are getting near an overflow, renormalize everything down
C
       IF ( ABS(FC(L+1)) .LT. BIG )  GO TO 189
         DO 179  LL = L, LMAX
       FC(LL+1) = SMALL*FC(LL+1)
       FCP(LL+1) = SMALL*FCP(LL+1)
 179     CONTINUE
 189  CONTINUE
      F  = FC (LMIN1)
      R = FCP(LMIN1)/F
C
C     here we find
C        p + iq  =  (g'+if')/(g+if)
C     this section is used in all cases except when
C        15 < ETA < RHO < 2*ETA
C
 200  IF ( IGOTO .EQ. 3 )  GO TO 500
      IF ( IGOTO .EQ. 5 )  GO TO 400
C
C     now obtain p + i.q for lmin from continued fraction (32)
C     real arithmetic to facilitate conversion to ibm using real*8
 210  P  = 0.0
      Q  = RHOUSE - ETA
      PL = 0.0
      AR = -(ETA2 + XLL1)
      AI =   ETA
      BR = Q + Q
      BI = 2.0
      WI = ETA + ETA
      DR =   BR/(BR*BR + BI*BI)
      DI =  -BI/(BR*BR + BI*BI)
      DP = -(AR*DI + AI*DR)
      DQ =  (AR*DR - AI*DI)
C
C     loop and converge on p + iq
C
 230     P  =  P + DP
      Q  =  Q + DQ
      PL = PL + 2.0
      AR = AR + PL
       AI = AI + WI
      BI = BI + 2.0
      D  = AR*DR - AI*DI + BR
         DI = AI*DR + AR*DI + BI
         T  = 1.0/(D*D + DI*DI)
      DR =  T*D
       DI = -T*DI
      H  = BR*DR - BI*DI - 1.0
        X  = BI*DR + BR*DI
      T  = DP*H  - DQ*X
       DQ = DP*X  + DQ*H
       DP = T
      IF(PL.GT.46000.) GO TO 920
      IF(ABS(DP)+ABS(DQ).GE.(ABS(P)+ABS(Q))*ACC) GO TO 230
      P  = P/RHOUSE
      Q  = Q/RHOUSE
C
C     we now have  r  and  p+iq,  is this enough
C
      IF ( IGOTO .EQ. 2 )  GO TO 400
C
C     solve for fp,g,gp and normalise f  at l=lmin
C
C     since this is for  RHO > RHO(turn), f and g are reasonable
C     numbers
C
      X = (R-P)/Q
      FMAG = SQRT( 1/(Q*(1+X**2)) )
      W = FMAG/ABS(F)
      F = W*F
      G = F*X
      GP = R*G - 1/F
      IF ( IGOTO .EQ. 4 )  GO TO 600
      GO TO 800
C
C     here   RHO < ETA  or  RHO < 2*ETA < 20  or  RHO < .45
C     we use the maclauren series to get  f( l=0, ETA, RHO )
C
C     first compute  RHO*c(l=0, ETA)
C
 400  C = 2*PI*ETA
      IF ( ABS(C) .GT. .5 )  GO TO 410
C
C     use maclaurin expansion of  x / (exp(x)-1)
C
      X = 0
      T = 1
      AR = 1
      BR = C
      AI = 1
      C = 1
 405     AI = AI + 1
      AR = AR*BR/AI
      C = C + AR
      IF ( ABS(AR) .GE. ACC*C )  GO TO 405
      C = 1/C
      GO TO 430
C
C     here ETA is not tiny.
C
 410  IF ( ETA .GT. 0 )  GO TO 420
      C = -C
      X = 0
      T = 1
      GO TO 425
 420  X = -SMALLN - PI*ETA
      T = SMALL
 425  IF ( C .LT. PRECLN )  C = C / (1-EXP(-C))
 430  C = RHO*SQRT(C)
      B1 = 1
      B2 = ETA*RHO
      SUM = B1 + B2
      AI = 6
      DI = 6
      DO 449  I = 1, 10000
        B3 = ( (2*ETA*RHO)*B2 - (RHO**2)*B1 ) / AI
      AI = AI + DI
      DI = DI + 2
       SUM = SUM + B3
      STOP = ABS(B1) + ABS(B2) + ABS(B3)
      B1 = B2
         B2 = B3
         IF ( ABS(SUM) .LT. BIG )  GO TO 445
       X = X - SMALLN
      SUM = SUM*SMALL
         B1 = B1*SMALL
      B2 = B2*SMALL
 445     IF ( STOP .LT. ACC*ABS(SUM) )  GO TO 450
 449  CONTINUE
      IRET = 8
      RETURN
C
 450  SUM = ( C*EXP(X)*SUM ) * T
C
C     did it underflow
C
      IF ( SUM .EQ. 0 )  GO TO 900
C
C     we now have  f (=sum),  r,  and p  ( p only if RHO > .005 )
C     use the wronskian as the 4th condition
C
      W = SUM/F
      F = SUM
      IF ( IGOTO .EQ. 5 )  GO TO 850
      X = (R-P)*F
      IF ( ABS(X) .GT. PRERT3 )  GO TO 480
C
C     here f**3 and f**4 terms are less than machine precision
C
      G = 1/X
      GP = P*G
      GO TO 800
C
C     here we must include f**3, f**4; we must also worry about
C     which sign of the root to use.
C     the positive root applies for g > f; else the negative root
C     we use q in determining which is correct
C
 480  B1 = .5/X
      B2 = B1 * SQRT(1-4*(X*F)**2)
      G = B1 + B2
C     g > f in all of region 2 for ETA > 0
      IF ( ETA .GE. 0 )  GO TO 490
      SUM = 1/Q - F**2
      GP = B1 - B2
      IF ( ABS(G**2-SUM) .GT. ABS(GP**2-SUM) )  G = GP
 490  GP = P*G - X*F/G
      GO TO 800
C
C     ETA > 15  and  ETA < RHO < 2*ETA
C
C     we find g and g' for lmin, RHO=2*ETA using the above method
C     consisting of r, p+iq, and w.
C
 500  RHOUSE = ETA+ETA
      PL = LMIN+1
      IGOTO = 4
      GO TO 105
C
C     now we have  g, g'  at the turning point, go in using taylor
C
C
 600  DEL = RHOUSE - RHO
      B1 = G
      B2  = -DEL*GP
      B3 = 0
      G = B1+B2
      ACCR = ACC/2
      DELINV = -1/DEL
      DFACTR = 3*DELINV
      X = DEL/RHOUSE
      AI = X+X
      DI = AI+AI
      AR = 6
      DR = 6
      DO 639  I = 1, 10000
      S = ( AI*B3 + (X*DEL**2)*B1 ) / AR
      AR = AR + DR
      DR = DR + 2
       AI = AI + DI
      DI = DI + 2*X
      G = G + S
       GP = GP + DFACTR*S
       IF ( G .GE. VRYBIG )  GO TO 900
         DFACTR = DFACTR + DELINV
        B1 = B2
         B2 = B3
         B3 = S
      IF ( S .LT. ACCR*G )  GO TO 650
 639  CONTINUE
      IRET = 9
      RETURN
C
C     here we have  r = f'/f,  g,  g'
C     use wronskian as the 4th condition
C
 650  F = FC(LMIN1)
      R = FCP(LMIN1)/F
      SUM = 1/(R*G-GP)
      W = SUM/F
      F = SUM
C
C     we now have  f, r = f'/f, g, g'  at lmin
C
C     upward recursion from GC(lmin) and GCP(lmin),stored values are RHO
C     renormalise FC,FCP for each l-value
C
 800  GC (LMIN1) = G
      GCP(LMIN1) = GP
      FC(LMIN1) = F
      FCP(LMIN1) = R*F
      IRET = 0
      IF(LMAX.EQ.LMIN)  RETURN
      DO  829  L = LMIN1,LMAX
      T        = GC(L+1)
      GC (L+1) = (GC(L)*GC (L+1) - GCP(L))/GCP(L+1)
      GCP(L+1) =  GC(L)*GCP(L+1) - GC(L+1)*T
      FC (L+1) = W*FC (L+1)
 829     FCP(L+1) = W*FCP(L+1)
 840  IF ( ABS(FC(LMAX+1))+ABS(FCP(LMAX+1)) .EQ. 0 )  IRET = IRET+1
      RETURN
C
C     RHO < .005;  we cannot find p or q and so return only f, f'.
C
 850  FC(LMIN1) = F
      FCP(LMIN1) = R*F
      IRET = 2
      IF ( LMAX .EQ. LMIN )  RETURN
      DO 859  L = LMIN1, LMAX
      FC(L+1) = W*FC(L+1)
      FCP(L+1) = W*FCP(L+1)
 859  CONTINUE
      GO TO 840
C
C     f and g are out of the machine exponent range for lmin.
C     it will be even worse for  l > lmin  so give up and return
C
 900  IRET = 4
      RETURN
C
C     p + iq failed to converge
 920  IRET = 7
      RETURN
C
      END
