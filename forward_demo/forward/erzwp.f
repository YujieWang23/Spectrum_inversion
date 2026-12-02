C----------------------------------------------------------------------
C                      ** ERZWP - IS **
C     Original software by Brian L. N. Kennett
C     Software archive: https://doi.org/10.5281/zenodo.7384357
C
C         FREQUENCY_SLOWNESS RESPONSE - surface source
C
C         The calculation scheme is described and illustrated in :
C
C         B.L.N. KENNETT  1980  Seismic waves in a stratified
C         half space  II - Theoretical seismograms
C         Geophys J R astr Soc  61, 1-10
C
C         The program is designed to run in three steps
C         1)   Construction of response in Transform domain
C         2)   Integration step
C         3)   Plotting step (external)
C
C++++++  INPUT from command file
C
c  "ERZWP-iso   ewg 4  "                   # Title
c  "dlr-ewg4-t0.wpz"                       # File for W-P seismogram output
c  "ewg4.mod"                              # Velocity model file
c    200                                   # Number of slownesses (<2500)
c    0.2500                                # Minimum slowness
c    2.5000                                # Maximum slowness
c    200                                   # Number of frequencies
c    5.00                                  # Mininum Frequency
c    90.00                                 # Maximum Frequency
c    0                                     #  0 = P, 1 = S
C   
C NOTE:
C------
C  The 3- component seismic wave field is evaluated for a suite of 
C   slowness and frequencies
C  
C
C VARIABLES : 
C----------
C   
C  The action of the program is controlled by an internal
C  set of 15 switches and parameters - ISW
C                                                                  Aliases
C
C           ISW(1)      -      NUMBER OF LAYERS                        NL
C
C           ISW(2)     =  0     P response
C                      =  1     S response
C
C           ISW(6)     =  0      HALF SPACE - FREE SURFACE       (HS) NFS
C
C           ISW(7)     =  1      Ground Displacement             (GD) NGD
C
C        FREQUENCY WINDOW
C             NF   - Number of frequencies (<500)
C             FMIN - Minimum Frequency
C             FMAX - Maximum frequency
C
C        SLOWNESS WINDOW
C             NRP - NUMBER OF RAY PARAMETERS CONSIDERED (<500)
C             PMN - MINIMUM SLOWNESS
C             PMX - MAXIMUM SLOWNESS
C
C        VELOCITY MODEL (read in from specified file)
C         For each layer we have to specify
C             NR    -  RAY INDEX
C             ALF   -  P WAVE VELOCITY
C             BET   -  S WAVE VELOCITY
C             RHO   -  DENSITY
C             HL    -  LAYER THICKNESS
C             QAI   -  1.0/QA (ATTENUATION FOR P)
C             QBI   -  1.0/QB (ATTENUATION FOR S)
C
C      The ray index NR controls the way in which the layer is treated
C      when the reflection and transmission properties are built up
C           NR   =   0  TRANSMISSION THROUGH  LAYER
C                =   1  PRIMARY PATH IN LAYER
C                       (excludes all internal multiples in layer)
C                =   2  SOME INTERNAL REFLECTIONS IN LAYER
C                =   3  ALL POSSIBLE REFLECTIONS IN LAYER
C
C        The possible ray paths are compounded when the reflectivity
C        of the layering is calculated by a recursive scheme in
C        which the effect of a layer is added at the top of the
C        stack - it is therefore difficult to predict exactly which
C        internal reflections will be present if NR=2 is used.
C        Generally NR= 1 or 3 are most useful.
C
C----------------------------------------------------------------------
C*************
C
C       B.L.N. KENNETT
C       CAMBRIDGE UNIVERSITY       FEBRUARY 1983
C       RSES ANU                   JULY 1987/MARCH 1991
C                                  OCTOBER 1999
Cd*#                               NOVEMBER 2020
Cd*#                               MAY 2021, OCTOBER 2021
cwp                                August 2022
C
C*************
C**
    include 'erzwp-iso.inc'
C**
      COMMON /STACK/
     %     RPP,RPS,RSP,RSS,RHH,TPP,TPS,TSP,TSS,THH,
     %     P,PQ,QAJF,QBJF,QMJF,AMUF,W
      COMPLEX*16
     %     RPP,RPS,RSP,RSS,RHH,TPP,TPS,TSP,TSS,THH,
     %     P,PQ,QAJF,QBJF,QMJF,AMUF,W
C**
      COMPLEX CZERO,YI
      character*30 velfil,wpfil,rtitle
      character*24 cstring
      character*2 iexp,ifs,idf,idw,itxp,ipc,itp
      character*2 iwav,igd
C++
      CZERO = (0.0,0.0)
      YI = (0.0,1.0)
      HSR = 0.0
C                                           INPUT OF PARAMETERS
      READ(5,*) rtitle
C
      READ(5,*) wpfil
      open(11,file=wpfil,form="formatted")
C                                   Control parameters
      ISW(4) = 0
      ISW(11) = 0
      ISW(7) = 0
C
      READ(5,*) velfil
      open(7,file=velfil)
C
      ISW(6) = 0
      READ(5,*) ipc
C                                    Slowness parameters
      IF(ipc.eq."SL") then
        READ(5,*) NRP
        READ(5,*) PMN
        READ(5,*) PMX
        DPC = (PMX-PMN)/float(NRP-1)
        P = PMN
        do LP = 1,NRP
         PG(LP) = P
         P = P+DPC
        enddo
      ELSEIF(ipc.eq."PH") then
        READ(5,*) NRP
        READ(5,*) CMN
        READ(5,*) CMX        
        DPC = (CMX-CMN)/float(NRP-1)
        CC = CMN
        do LP = 1,NRP
         PG(LP) = 1.0/CC
         CC = CC+DPC
        enddo
      ENDIF
C                                    Frequencies
      READ(5,*) NF
      READ(5,*) FMin
      READ(5,*) FMax
      DELF = (FMax-FMin)/float(NF-1)
      F = Fmin
      do lf = 1,nf
        ff(lf) = F
        F = F+DELF
      enddo
      read(5,*) nresp
      ISW(2) = nresp
C                                    Source default
      JS = 2
C                                           VELOCITY DISTRIBUTION
C                                           INPUT AND OUTPUT
      WRITE(6,120) rtitle
*     WRITE(6,110)
C                                    Read velocity file
      READ(7,*) cstring
      READ(7,*) nla,ndy
      NL = nla+1
      ISW(1) = NL
      DO 20 J=2,NL
        READ(7, * )  NR(J),ALF,BET,RHO(J),HL(J),QAI,QBI
        BEO = BET
        if(j.eq.2) then
          NR(1) = NR(2)
          RHO(1) = RHO(2)
          HL(1) = 0.0
* 	      WRITE(6,111) NR(1),ALF,BET,RHO(1),HL(1),QAI,QBI
     	endif
*        WRITE(6,111) NR(J),ALF,BET,RHO(J),HL(J),QAI,QBI
        CQA = 1.0-0.5*YI*QAI
       	CQB = 1.0-0.5*YI*QBI
        ALSQ(J) = ALF*ALF*CQA*CQA
        BESQ(J) = BET*BET*CQB*CQB
 20   CONTINUE
      ALSQ(1) = ALSQ(2)
      BESQ(1) = BESQ(2)
C                                           Source level parameters
      JS = 2
      HSS = 0.0
      HBS = HL(2)
      HAS = 0.0
      ALFSSQ = ALSQ(JS)
      BETSSQ = BESQ(JS)
      RHOS = RHO(JS)
      NSA = NL-JS
      JSA = JS-1
C
C                                           PARAMETER OUTPUT
      WRITE(6,113) (ISW(J),J=1,15)
      WRITE(6,130) JS,HSS,NSA,HBS,JSA,HAS
      WRITE(6,116) FMIN, FMAX, DELF
      WRITE(6,123) PMN, PMX, DPC
C
C                                   CALCULATE MEDIUM RESPONSE
CD*
        CALL WPRESPON
CD*
      WRITE(6,137)
C
      write(11,*) nf,nrp
      do lf=1,nf
        write(11,*) FF(lf)
        write(11,*) "RU:",(PG(lp),cabs(RU(lp,lf)), lp=1,nrp)     
        write(11,*) "RV:",(PG(lp),cabs(RV(lp,lf)), lp=1,nrp)     
        write(11,*) "RW:",(PG(lp),cabs(RW(lp,lf)), lp=1,nrp)    
      enddo 
C
 110       FORMAT(/,1X,'LAYER STRUCTURE',/,
     &3X,' NR     ALPHA     BETA       RHO      THICK    QAI       QBI'
     &,/,3X,' NR     KM/S      KM/S      MG/M3      KM  ',/)
 111       FORMAT(1X,I4,6F10.5)
 113       FORMAT(1X,/,1X,'SWITCHES',/,1X,5I6,/,1X,5I6,/,1X,5I6,/)
 116       FORMAT(1X,'FMIN',F10.3,'   FMAX',F10.3,'   DELF:',F10.4,/)
 120       FORMAT(1X,'**  ERZWP-IS **','RUN :',A,/)
 123       FORMAT(1X,'PMN:',F10.5,'   PMX:',F10.5,'   DELP',F10.5,/)
 130       FORMAT(1X,'SOURCE PARAMETERS:',/
     1          3X,' JS:',I10,5X,'HSS:',F10.3,4X,/,
     2          1X,'BELOW SOURCE : RDSL',/,
     3          3X,'NSA:',I10,5X,'HBS:',F10.3,/,
     4          1X,'ABOVE SOURCE : RUFS',/,
     5          3X,'JSA:',I10,5X,'HAS:',F10.3,/)
 137       FORMAT(/,1X,'** TRANSFORMS CALCULATED **'/)

C
 99   CONTINUE
      END

      SUBROUTINE WPRESPON
C-----------------------------------------------------------
C     **  ZERT  ** :  SUBROUTINE WPRESPON
C                      CALCULATES THE FREQUENCY SPECTRUM OF
C                      SURFACE DISPLACEMENT 
C
C          W    -    2.0*PI*FREQUENCY
C          P    -    HORIZONTAL SLOWNESS (RAY PARAMETER)
C          QA.  -    VERTICAL SLOWNESS FOR  P  WAVES
C          QB.  -    VERTICAL SLOWNESS FOR  S  WAVES
C          AMUF -    SURFACE RIGIDITY
C
C        REFLECTION COEFFICIENTS FROM BELOW SOURCE
C          RDSLPP,RDSLPS,RDSLSP,RDSLSS,RDSLHH
C        REFLECTION COEFFICIENTS FROM ABOVE SOURCE
C          RUFSPP,RUFSPS,RUFSSP,RUFSSS,RUFSHH
C       DISPLACEMENT TRANSFER COEFFICIENTS TO SURFACE FROM
C       UPGOING WAVE AT SOURCE
C          YMFSUP,YMFSUS,YMFSVP,YMFSVS,YMFSWH
C       where   YMFS = (MUF + MDF*RF)*( I - RDRS*RF)**-1 *TURS
C       in terms of displacement transforms MU,MD
C       and surface reflection matrix RF
C
C-------------------------------------------------------------
C**
C     B.L.N. KENNETT      FEBRUARY 1979/August 2022
C**
      include 'erzwp-iso.inc'
C
      COMMON /STACK/
     %     RPP,RPS,RSP,RSS,RHH,YUP,YUS,YVP,YVS,YWH,
     %     P,PQ,QAJF,QBJF,QMJF,AMUF,W
      COMPLEX*16
     %     RPP,RPS,RSP,RSS,RHH,YUP,YUS,YVP,YVS,YWH,
     %     P,PQ,QAJF,QBJF,QMJF,AMUF,W
C**
      COMPLEX YI
      COMPLEX*16
     #  RP,RS,RH,YIW,DET,
     #  AIJS,BIJS,PQA,PQB,YA,PHPP,PHPS,PHSS,
     #  UPP,UPS,USP,USS,UHH,
     #  WPP,WPS,WSP,WSS,WHH,
     #  ZUP,ZUS,ZVP,ZVS,ZWH,
     #  RDSLPP,RDSLSP,RDSLPS,RDSLSS,RDSLHH,
     #  RUFSPP,RUFSPS,RUFSSP,RUFSSS,RUFSHH,
     #  YMFSUP,YMFSUS,YMFSVP,YMFSVS,YMFSWH
      COMPLEX*16 WFAC
      REAL*8 QQA(2),QQR,QQI
      COMPLEX*16 QQC,CDZERO,CDONE
      EQUIVALENCE (QQC,QQA(1),QQR),(QQA(2),QQI)
C*BK
C**
      CDONE = (1.0D0,0.0D0)
      CDZERO = (0.0D0,0.0D0)
      YI = (0.0,1.0)
C
      NL  = ISW(1)
      NFS = ISW(6)+1
      NGD = ISW(7)
C
C                                INTEGRATION PARAMETERS
      PI2 = 8.0*ATAN(1.0)
      DW = PI2*DELF
      NW = NF
C
      WRITE(6,110) NF,NRP
 110   FORMAT(/,2X,'** WPRESPON **',//,
     2      4X,'DIMENSIONS OF TRANSFORM ARRAY ',/,
     3      5X,'NF :',I10,5X,' NRP :',I10,/)
C
C 
*      AMUF = RHO(1)*BESQ(1)
      AIJS = 1.0/ALFSSQ
      BIJS = 1.0/BETSSQ
C#
C# # #              # # # # # # # # # # # # # #   SLOWNESS LOOP
C#
c     write (6,*) TMXX,TMYY,TMZZ,CMA,CMG,DMG
c
      DO 2000 LP = 1,NRP
       P = PG(LP)
       PQ = P*P
C
       QAS = CDSQRT(AIJS-PQ)
       QBS = CDSQRT(BIJS-PQ)
*       YAS = -2.0*PQ+BIJS
C
C                               Calculate frequency independent
C                               reflection and transmission
C                               coefficients for all interfaces
       CALL RFACE
C
C                               Calculate frequency independent
C                               part of source excitation
        CALL RYFUP0
C
C                               include phase term in source layer
C                               (limiting decay in evanescence to
C                                avoid underflows)
        YMFSUP = YUP
        YMFSUS = YUS
        YMFSVP = YVP
        YMFSVS = YVS
        YMFSWH = YWH
        RUFSPP = RPP
        RUFSPS = RPS
        RUFSSP = RSP
        RUFSSS = RSS
        RUFSHH = RHH
C
      LW = 1
C* * *                    * * * * * * * * * * *  FREQUENCY LOOP
      DO 3000 LF=1,NF
        W = PI2*FF(LF)
C
C                               Calculate reflection coefficients
C                               from below source
        CALL RTDN
C
C                               include phase terms in source layer
        YIW = YI*W
        PHPP = CDEXP(YIW*HBS*QAS)
        PHSS = CDEXP(YIW*HBS*QBS)
c
        PHPS = PHPP*PHSS
        PHPP = PHPP*PHPP
        PHSS = PHSS*PHSS
        RDSLPP = RPP*PHPP
        RDSLPS = RPS*PHPS
        RDSLSP = RSP*PHPS
        RDSLSS = RSS*PHSS
        RDSLHH = RHH*PHSS
C
C                               Calculate reflection and
C                               displacement transfer
C                               for region above source
C                               (including effect of free surface
C                                - if present)

C
C                               STACK REFLECTION COEFFICIENTS
C                               CALCULATED
C
C                               NOW CALCULATE SURFACE RESPONSE
C
C                               Full stack reverberations
C                                  ( I - RDSL*RUFS ) ** -1
C                               determines secular function
        UPP = RDSLPP*RUFSPP+RDSLPS*RUFSSP
        UPS = RDSLPP*RUFSPS+RDSLPS*RUFSSS
        USP = RDSLSP*RUFSPP+RDSLSS*RUFSSP
        USS = RDSLSP*RUFSPS+RDSLSS*RUFSSS
        UHH = RDSLHH*RUFSHH
C
         UPP = CDONE-UPP
         USS = CDONE-USS
         DET = UPP*USS-USP*UPS
         WPP = USS/DET
         WPS = UPS/DET
         WSP = USP/DET
         WSS = UPP/DET
         UHH = CDONE-UHH
         WHH = CDONE/UHH
C
C                               Include displacement transfer to surface
C                               -allows for near receiver reverberations
        ZUP = YMFSUP*WPP+YMFSUS*WSP
        ZUS = YMFSUP*WPS+YMFSUS*WSS
        ZVP = YMFSVP*WPP+YMFSVS*WSP
        ZVS = YMFSVP*WPS+YMFSVS*WSS
        ZWH = YMFSWH*WHH
C                                 
C                                 Combine medium response with specific
C                                 source terms
C
         RU(LP,LF) = (ZUP*RDSLPP+ZUS*RDSLSP)
         IF(ISW(2).eq.0) then
           RV(LP,LF) = (ZVP*RDSLPP+ZVS*RDSLSP)
         ELSEIF(ISW(2).eq.1) then
           RV(LP,LF) = (ZVP*RDSLPS+ZVS*RDSLSS)
         ENDIF
         RW(LP,LF) = ZWH*RDSLHH
1400   CONTINUE
C                        @ @ @ @ @ @ @ @ @ END OF AZIMUTHAL ORDER LOOP
C
 3000   CONTINUE
C* * *                   * * * * * * * * * END OF FREQUENCY LOOP
C     
 2000   CONTINUE
C
C# # #                   # # # # # # # # # END OF SLOWNESS LOOP
C
      RETURN
      END

      SUBROUTINE RFACE
C -----------------------------------------------------------------
C      **  ZERT  ** :   SUBROUTINE RFACE
C                       INTERFACE REFLECTION AND
C                       TRANSMISSION COEFFICIENTS
C                         - AT FIXED SLOWNESS P
C-------------------------------------------------------------------
C**
C      B.L.N. KENNETT      OCTOBER 1978 :: FEBRUARY 1983
C**
     include 'erzwp-iso.inc'
C**
      COMMON /STACK/
     %     RPP,RPS,RSP,RSS,RHH,TPP,TPS,TSP,TSS,THH,
     %     P,PQ,QAJF,QBJF,QMJF,AMUF,W
      COMPLEX*16
     %     RPP,RPS,RSP,RSS,RHH,TPP,TPS,TSP,TSS,THH,
     %     P,PQ,QAJF,QBJF,QMJF,AMUF,W
C**
      COMPLEX*16
     #  FD,GD,RC,CJ,CJPQ,EJ,FJ,HJ,DJ,
     #  AIJ,AIJB,BIJ,BIJB,QAJ,QAJB,QBJ,QBJB,CDTWO
      REAL*8 QQA(2),QQR,QQI
      COMPLEX*16 QQC
      EQUIVALENCE (QQC,QQA(1),QQR),(QQA(2),QQI)
      DATA CDTWO/(2.0D0,0.0D0)/
C**
      NL = ISW(1)
       PQ = P*P
C                    < < < < < < < < < < LOOP OVER LAYERING TO CALCULATE
C                                        INTERFACE COEFFS.
      NLA = NL-1
      J = NL
      DO 1000 LK=1,NLA
      JB = J-1
      IF(J.NE.NL) GO TO 240
      ROJ = RHO(J)
      AIJ = 1.0/ALSQ(J)
      BIJ = 1.0/BESQ(J)
      QAJ = CDSQRT(AIJ-PQ)
      QBJ = CDSQRT(BIJ-PQ)
 240  DEJ = HL(J)
      ROJB = RHO(JB)
      AIJB = 1.0/ALSQ(JB)
      QAJB = CDSQRT(AIJB-PQ)
      BIJB = 1.0/BESQ(JB)
      QBJB = CDSQRT(BIJB-PQ)
C                                      CALCULATE INTERFACE REFLECTION
C                                      AND TRANSMISSION COEFFICIENTS
C                                          downward reflection
      CJ = CDTWO*(ROJB/BIJB-ROJ/BIJ)
      CJPQ = CJ*PQ
      EJ = CJPQ-ROJB
      FJ = CJPQ+ROJ
      HJ = EJ+ROJ
      RRJ = ROJ*ROJB
      FD = PQ*HJ*HJ+QAJ*(QBJ*EJ*EJ+RRJ*QBJB)
      GD = QAJB*(QBJB*(CJ*CJPQ*QAJ*QBJ+FJ*FJ)+RRJ*QBJ)
      RC = CDTWO*P *(HJ*FJ+CJ*EJ*QAJ*QBJ)
      DJ = GD+FD
C*
      QQC = (GD-FD)/DJ
      RDPPR(LK) = QQR
      RDPPI(LK) = QQI
      QQC = -QBJB*RC/DJ
      RDPSR(LK) = QQR
      RDPSI(LK) = QQI
      QQC = -QAJB*RC/DJ
      RDSPR(LK) = QQR
      RDSPI(LK) = QQI
      QQC = (FD-GD+CDTWO*RRJ*(QBJ*QAJB-QBJB*QAJ))/DJ
      RDSSR(LK) = QQR
      RDSSI(LK) = QQI
C*
C                                          transmission
      RC = CDTWO*(EJ*QBJ-FJ*QBJB)/DJ
      QQC = -ROJB*QAJB*RC
      TDPPR(LK) = QQR
      TDPPI(LK) = QQI
      QQC = -ROJ*QAJ*RC
      TUPPR(LK) = QQR
      TUPPI(LK) = QQI
      RC = CDTWO*(EJ*QAJ-FJ*QAJB)/DJ
      QQC = -ROJB*QBJB*RC
      TDSSR(LK) = QQR
      TDSSI(LK) = QQI
      QQC = -ROJ*QBJ*RC
      TUSSR(LK) = QQR
      TUSSI(LK) = QQI
      RC = CDTWO*P *(HJ+CJ*QAJ*QBJB)/DJ
      QQC =  ROJB*QAJB*RC
      TDSPR(LK) = QQR
      TDSPI(LK) = QQI
      QQC =  ROJ*QBJ*RC
      TUPSR(LK) = QQR
      TUPSI(LK) = QQI
      RC = CDTWO*P *(HJ+CJ*QBJ*QAJB)/DJ
      QQC = -ROJB*QBJB*RC
      TDPSR(LK) = QQR
      TDPSI(LK) = QQI
      QQC = -ROJ*QAJ*RC
      TUSPR(LK) = QQR
      TUSPI(LK) = QQI
C*
C                                          upward reflection
      FD = PQ*HJ*HJ+QAJB*(QBJB*FJ*FJ+RRJ*QBJ)
      GD = QAJ*(QBJ*(CJPQ*CJ*QAJB*QBJB+EJ*EJ)+RRJ*QBJB)
      DJ = GD+FD
      RC = CDTWO*P *(HJ*EJ+CJ*QAJB*QBJB*FJ)
      QQC = (GD-FD)/DJ
      RUPPR(LK) = QQR
      RUPPI(LK) = QQI
      QQC = -QBJ*RC/DJ
      RUPSR(LK) = QQR
      RUPSI(LK) = QQI
      QQC = -QAJ*RC/DJ
      RUSPR(LK) = QQR
      RUSPI(LK) = QQI
      QQC = (FD-GD-CDTWO*RRJ*(QAJB*QBJ-QAJ*QBJB))/DJ
      RUSSR(LK) = QQR
      RUSSI(LK) = QQI
C*
C                                       SH WAVE COEFFICIENTS
C                                 nb ruhh=-rdhh,tuhh*tdhh=1.-rdhh**2
      EJ = ROJ*QBJ/BIJ
      FJ = ROJB*QBJB/BIJB
      RC = EJ+FJ
      QQC = (FJ-EJ)/RC
      RDHHR(LK) = QQR
      RDHHI(LK) = QQI
      RUHHR(LK) = -QQR
      RUHHI(LK) = -QQI
      QQC = CDTWO*FJ/RC
      TDHHR(LK) = QQR
      TDHHI(LK) = QQI
      QQC = CDTWO*EJ/RC
      TUHHR(LK) = QQR
      TUHHI(LK) = QQI
C
C                                        PHASE FACTORS FOR LAYER
      HP(LK) = DEJ*QAJ
      HS(LK) = DEJ*QBJ
C
      QAJ = QAJB
      QBJ = QBJB
      BIJ = BIJB
      AIJ = AIJB
      ROJ = ROJB
      J = J-1
 1000   CONTINUE
C                   < < < < < < < < < < < < < END OF LAYER LOOP ONE
C
      QAJF = QAJ
      QBJF = QBJ
      QMJF = FJ
C
      RETURN
      END

       SUBROUTINE RTDN
C-----------------------------------------------------------------------------
C      **  ZERT  ** : SUBROUTINE RTDN
C
C                      CALCULATES THE REFLECTION (AND TRANSMISSION)
C                      COEFFICIENT MATRICES FOR A DOWNWARD
C                      INCIDENT WAVE ON A STACK OF UNIFORM
C                      LAYERS
C
C-----------------------------------------------------------------------------
C**
C        B.L.N. KENNETT      OCTOBER 1978
C**
      include 'erzwp-iso.inc'
C**
      COMMON /STACK/
     %     RPP,RPS,RSP,RSS,RHH,TPP,TPS,TSP,TSS,THH,
     %     P,PQ,QAJF,QBJF,QMJF,AMUF,W
      COMPLEX*16
     %     RPP,RPS,RSP,RSS,RHH,TPP,TPS,TSP,TSS,THH,
     %     P,PQ,QAJF,QBJF,QMJF,AMUF,W
C**
      COMPLEX*16
     #  YDIW,PHPP,PHPS,PHSS
      REAL*8
     #  RPPR,RPPI,RPSR,RPSI,RSPR,RSPI,RSSR,RSSI,
     #  TPPR,TPPI,TPSR,TPSI,TSPR,TSPI,TSSR,TSSI,
     #  UPPR,UPPI,UPSR,UPSI,USPR,USPI,USSR,USSI,
     #  VPPR,VPPI,VPSR,VPSI,VSPR,VSPI,VSSR,VSSI,
     #  WPPR,WPPI,WPSR,WPSI,WSPR,WSPI,WSSR,WSSI,
     #  UHHR,UHHI,VHHR,VHHI,RHHR,RHHI,THHR,THHI,
     #  WHHR,WHHI,DETT,DETR
      REAL*8 QQA(2),QQR,QQI,RT,DONE
      COMPLEX*16 QQC
      EQUIVALENCE (QQC,QQA(1),QQR),(QQA(2),QQI)
      COMPLEX*16 YDI,CDZERO
      DATA YDI,CDZERO,DONE/(0.0D0,1.0D0),(0.0D0,0.D0),1.0D0/
C**
      NL  = ISW(1)
      J   = NL-1
      NSA = NL-JS
C                                      INITIAL CONDITIONS FOR ITERATION
CC                                            transmission
       TPPR = TDPPR(1)
       TPPI = TDPPI(1)
       TPSR = TDPSR(1)
       TPSI = TDPSI(1)
       TSPR = TDSPR(1)
       TSPI = TDSPI(1)
       TSSR = TDSSR(1)
       TSSI = TDSSI(1)
       THHR = TDHHR(1)
       THHI = TDHHI(1)
C                                             reflection
      RPPR = RDPPR(1)
      RPPI = RDPPI(1)
      RPSR = RDPSR(1)
      RPSI = RDPSI(1)
      RSPR = RDSPR(1)
      RSPI = RDSPI(1)
      RSSR = RDSSR(1)
      RSSI = RDSSI(1)
      RHHR = RDHHR(1)
      RHHI = RDHHI(1)
      IF(NSA.LT.2) GO TO 1200
      DO 1100 LK = 2,NSA
C                                USE RECURSIVE SCHEME TO ADD
C                                A LAYER TO STACK FOR REFLECTION COEFFS
C
C                                          add in phase factors for layer
      YDIW = YDI*W
      QQC = YDIW*HP(LK)
      IF(QQR.GT.-32.0D0) GO TO 220
      PHPP = CDZERO
      GO TO 230
 220  PHPP = CDEXP(QQC)
 230  QQC = YDIW*HS(LK)
      IF(QQR.GT.-32.0D0) GO TO 240
      PHSS = CDZERO
      GO TO 250
 240  PHSS = CDEXP(QQC)
 250  CONTINUE
C                                                reflection
      PHPS = PHPP*PHSS
      PHPP = PHPP*PHPP
      PHSS = PHSS*PHSS
C
      QQR = RPPR
      QQI = RPPI
      QQC = PHPP*QQC
      RPPR = QQR
      RPPI = QQI
      QQR = RPSR
      QQI = RPSI
      QQC = PHPS*QQC
      RPSR = QQR
      RPSI = QQI
      QQR = RSPR
      QQI = RSPI
      QQC = PHPS*QQC
      RSPR = QQR
      RSPI = QQI
      QQR = RSSR
      QQI = RSSI
      QQC = PHSS*QQC
      RSSR = QQR
      RSSI = QQI
CH
      QQR = RHHR
      QQI = RHHI
      QQC = PHSS*QQC
      RHHR = QQR
      RHHI = QQI
CH
C                                COMPOSITION OF REFLECTIONS
C                                   transmission into layer
      IF (NR(J)-2) 300,400,400
 300  IF(NR(J)) 310,310,320
 310  RT = 0.0D0
      GO TO 330
 320  RT = DONE
 330  CONTINUE
      WPPR = TDPPR(LK)
      WPPI = TDPPI(LK)
      WPSR = TDPSR(LK)
      WPSI = TDPSI(LK)
      WSPR = TDSPR(LK)
      WSPI = TDSPI(LK)
      WSSR = TDSSR(LK)
      WSSI = TDSSI(LK)
      WHHR = TDHHR(LK)
      WHHI = TDHHI(LK)
      GO TO 750
C                                     layer reverberations
 400  RT = DONE
      UPPR = RUPPR(LK)*RPPR-RUPPI(LK)*RPPI+RUPSR(LK)*RSPR-RUPSI(LK)*RSPI
      UPPI = RUPPR(LK)*RPPI+RUPPI(LK)*RPPR+RUPSR(LK)*RSPI+RUPSI(LK)*RSPR
      UPSR = RUPPR(LK)*RPSR-RUPPI(LK)*RPSI+RUPSR(LK)*RSSR-RUPSI(LK)*RSSI
      UPSI = RUPPR(LK)*RPSI+RUPPI(LK)*RPSR+RUPSR(LK)*RSSI+RUPSI(LK)*RSSR
      USPR = RUSPR(LK)*RPPR-RUSPI(LK)*RPPI+RUSSR(LK)*RSPR-RUSSI(LK)*RSPI
      USPI = RUSPR(LK)*RPPI+RUSPI(LK)*RPPR+RUSSR(LK)*RSPI+RUSSI(LK)*RSPR
      USSR = RUSPR(LK)*RPSR-RUSPI(LK)*RPSI+RUSSR(LK)*RSSR-RUSSI(LK)*RSSI
      USSI = RUSPR(LK)*RPSI+RUSPI(LK)*RPSR+RUSSR(LK)*RSSI+RUSSI(LK)*RSSR
CH
      UHHR = RUHHR(LK)*RHHR-RUHHI(LK)*RHHI
      UHHI = RUHHR(LK)*RHHI+RUHHI(LK)*RHHR
CH
C*
      IF(NR(J)-2) 750,500,600
 500  UPPR = DONE+UPPR
      USSR = DONE+USSR
      UHHR = DONE+UHHR
      GO TO 700
C*
  600 VPPR = DONE-USSR
      VPPI = -USSI
      VSSR = DONE-UPPR
      VSSI = -UPPI
      VSPR = VPPR*VSSR-VPPI*VSSI-UPSR*USPR+UPSI*USPI
      VSPI = VPPI*VSSR+VPPR*VSSI-UPSI*USPR-UPSR*USPI
      DETT = VSPR*VSPR+VSPI*VSPI
      UPPR = (VPPR*VSPR+VPPI*VSPI)/DETT
      UPPI = (VPPI*VSPR-VPPR*VSPI)/DETT
      DETR = UPSR
      UPSR = (DETR*VSPR+UPSI*VSPI)/DETT
      UPSI = (UPSI*VSPR-DETR*VSPI)/DETT
      DETR = USPR
      USPR = (DETR*VSPR+USPI*VSPI)/DETT
      USPI = (USPI*VSPR-DETR*VSPI)/DETT
      USSR = (VSSR*VSPR+VSSI*VSPI)/DETT
      USSI = (VSSI*VSPR-VSSR*VSPI)/DETT
CH
      UHHR = DONE-UHHR
C     UHHI = UHHI
      DETT = UHHR*UHHR+UHHI*UHHI
      UHHR = UHHR/DETT
      UHHI = UHHI/DETT
CH
C*
  700 WPPR = UPPR*TDPPR(LK)-UPPI*TDPPI(LK)+UPSR*TDSPR(LK)-UPSI*TDSPI(LK)
      WPPI = UPPR*TDPPI(LK)+UPPI*TDPPR(LK)+UPSR*TDSPI(LK)+UPSI*TDSPR(LK)
      WPSR = UPPR*TDPSR(LK)-UPPI*TDPSI(LK)+UPSR*TDSSR(LK)-UPSI*TDSSI(LK)
      WPSI = UPPR*TDPSI(LK)+UPPI*TDPSR(LK)+UPSR*TDSSI(LK)+UPSI*TDSSR(LK)
      WSPR = USPR*TDPPR(LK)-USPI*TDPPI(LK)+USSR*TDSPR(LK)-USSI*TDSPI(LK)
      WSPI = USPR*TDPPI(LK)+USPI*TDPPR(LK)+USSR*TDSPI(LK)+USSI*TDSPR(LK)
      WSSR = USPR*TDPSR(LK)-USPI*TDPSI(LK)+USSR*TDSSR(LK)-USSI*TDSSI(LK)
      WSSI = USPR*TDPSI(LK)+USPI*TDPSR(LK)+USSR*TDSSI(LK)+USSI*TDSSR(LK)
      WHHR = UHHR*TDHHR(LK)-UHHI*TDHHI(LK)
      WHHI = UHHR*TDHHI(LK)+UHHI*TDHHR(LK)
C*
  750 VPPR = RPPR*WPPR-RPPI*WPPI+RPSR*WSPR-RPSI*WSPI
      VPPI = RPPR*WPPI+RPPI*WPPR+RPSR*WSPI+RPSI*WSPR
      VPSR = RPPR*WPSR-RPPI*WPSI+RPSR*WSSR-RPSI*WSSI
      VPSI = RPPR*WPSI+RPPI*WPSR+RPSR*WSSI+RPSI*WSSR
      VSPR = RSPR*WPPR-RSPI*WPPI+RSSR*WSPR-RSSI*WSPI
      VSPI = RSPR*WPPI+RSPI*WPPR+RSSR*WSPI+RSSI*WSPR
      VSSR = RSPR*WPSR-RSPI*WPSI+RSSR*WSSR-RSSI*WSSI
      VSSI = RSPR*WPSI+RSPI*WPSR+RSSR*WSSI+RSSI*WSSR
CH
      VHHR = RHHR*WHHR-RHHI*WHHI
      VHHI = RHHR*WHHI+RHHI*WHHR
CH
C                                    include transmission out of layer
C
C                                    Reflection
      RPPR = RDPPR(LK)*RT
     1   +TUPPR(LK)*VPPR-TUPPI(LK)*VPPI+TUPSR(LK)*VSPR-TUPSI(LK)*VSPI
      RPPI = RDPPI(LK)*RT
     1   +TUPPR(LK)*VPPI+TUPPI(LK)*VPPR+TUPSR(LK)*VSPI+TUPSI(LK)*VSPR
      RPSR = RDPSR(LK)*RT
     1   +TUPPR(LK)*VPSR-TUPPI(LK)*VPSI+TUPSR(LK)*VSSR-TUPSI(LK)*VSSI
      RPSI = RDPSI(LK)*RT
     1   +TUPPR(LK)*VPSI+TUPPI(LK)*VPSR+TUPSR(LK)*VSSI+TUPSI(LK)*VSSR
      RSPR = RDSPR(LK)*RT
     1   +TUSSR(LK)*VSPR-TUSSI(LK)*VSPI+TUSPR(LK)*VPPR-TUSPI(LK)*VPPI
      RSPI = RDSPI(LK)*RT
     1   +TUSSR(LK)*VSPI+TUSSI(LK)*VSPR+TUSPR(LK)*VPPI+TUSPI(LK)*VPPR
      RSSR = RDSSR(LK)*RT
     1   +TUSPR(LK)*VPSR-TUSPI(LK)*VPSI+TUSSR(LK)*VSSR-TUSSI(LK)*VSSI
      RSSI = RDSSI(LK)*RT
     1   +TUSPR(LK)*VPSI+TUSPI(LK)*VPSR+TUSSR(LK)*VSSI+TUSSI(LK)*VSSR
CH
      RHHR = RDHHR(LK)*RT  +  TUHHR(LK)*VHHR-TUHHI(LK)*VHHI
      RHHI = RDHHI(LK)*RT  +  TUHHR(LK)*VHHI+TUHHI(LK)*VHHR
CH
      J = J-1
 1100 CONTINUE
C                   > > > > > > > > > > > > END OF LAYER LOOP TWO
C                              return complex reflection and
C                              transmission coefficients
 1200  RPP = DCMPLX(RPPR,RPPI)
       RPS = DCMPLX(RPSR,RPSI)
       RSP = DCMPLX(RSPR,RSPI)
       RSS = DCMPLX(RSSR,RSSI)
       RHH = DCMPLX(RHHR,RHHI)
       TPP = DCMPLX(TPPR,TPPI)
       TPS = DCMPLX(TPSR,TPSI)
       TSP = DCMPLX(TSPR,TSPI)
       TSS = DCMPLX(TSSR,TSSI)
       THH = DCMPLX(THHR,THHI)
      RETURN
      END

       SUBROUTINE RYFUP0
C-----------------------------------------------------------------------------
C      **  ZERT  ** : SUBROUTINE RYFUP0
C
C                      CALCULATES THE REFLECTION (R) AND
C                      DISPLACEMENT TRANSFER (Y)
C                      MATRICES FOR A UPWARD INCIDENT WAVE
C                      ON A FREE SURFACE
C
C-----------------------------------------------------------------------------
C**
C        B.L.N. KENNETT      OCTOBER 1978 :: JULY 1980
C                            August 2022
C**
      include 'erzwp-iso.inc'
C**
      COMMON /STACK/
     %     RPP,RPS,RSP,RSS,RHH,YUP,YUS,YVP,YVS,YWH,
     %     P,PQ,QAJF,QBJF,QMJF,AMUF,W
      COMPLEX*16
     %     RPP,RPS,RSP,RSS,RHH,YUP,YUS,YVP,YVS,YWH,
     %     P,PQ,QAJF,QBJF,QMJF,AMUF,W
C**
      COMPLEX*16
     #  YDIW,CA,CB,CC,CD,PHPP,PHPS,PHSS,PQA,PQB,YA
      REAL*8
     #  RPPR,RPPI,RPSR,RPSI,RSPR,RSPI,RSSR,RSSI,
     #  YUPR,YUPI,YUSR,YUSI,YVPR,YVPI,YVSR,YVSI,
     #  UPPR,UPPI,UPSR,UPSI,USPR,USPI,USSR,USSI,
     #  VPPR,VPPI,VPSR,VPSI,VSPR,VSPI,VSSR,VSSI,
     #  VUPR,VUPI,VUSR,VUSI,VVPR,VVPI,VVSR,VVSI,
     #  WPPR,WPPI,WPSR,WPSI,WSPR,WSPI,WSSR,WSSI,
     #  UHHR,UHHI,VHHR,VHHI,RHHR,RHHI,YWHR,YWHI,
     #  WHHR,WHHI,VWHR,VWHI,DETT,DETR
      REAL*8 QQA(2),QQR,QQI,RT,DONE,GH
      COMPLEX*16 QQC
      EQUIVALENCE (QQC,QQA(1),QQR),(QQA(2),QQI)
      COMPLEX*16 YDI,CDZERO,CDTWO
      DATA YDI,CDZERO,CDTWO,DONE
     &      /(0.0D0,1.0D0),(0.0D0,0.0D0),(2.0D0,0.0D0),1.0D0/
C**
C
      PQA = CDTWO*P*QAJF
      PQB = CDTWO*P*QBJF
      YA  = -CDTWO*P*P+DONE/BESQ(1)
      CA  = PQA*PQB-YA*YA
      CD  = PQA*PQB+YA*YA
      CB = YDI*CDTWO*YA/(BESQ(1)*CD)
      CC = YDI*CDTWO*CDTWO*QAJF*QBJF/(BESQ(1)*CD)
      GH = 2.0D0
C
C                                 reflection/free surface
        QQC = CA/CD
        RPPR = QQR
        RPPI = QQI
        RSSR = -QQR
        RSSI = -QQI
        QQC = CDTWO*PQB*YA/CD
        RPSR = QQR
        RPSI = QQI
        QQC = CDTWO*PQA*YA/CD
        RSPR = QQR
        RSPI = QQI
        RHHR = DONE
        RHHI = 0.0D0
C                                       displacement transfer
       QQC = -QAJF*CB
       YUPR = QQR
       YUPI = QQI
       QQC = QBJF*CB
       YVSR = QQR
       YVSI = QQI
       QQC = P*CC
       YUSR = QQR
       YVPR = QQR
       YUSI = QQI
       YVPI = QQI
       YWHR = GH
       YWHI = 0.0D0
C
C                              return complex reflection and
C                              displacement coefficients
       RPP = DCMPLX(RPPR,RPPI)
       RPS = DCMPLX(RPSR,RPSI)
       RSP = DCMPLX(RSPR,RSPI)
       RSS = DCMPLX(RSSR,RSSI)
       RHH = DCMPLX(RHHR,RHHI)
       YUP = DCMPLX(YUPR,YUPI)
       YUS = DCMPLX(YUSR,YUSI)
       YVP = DCMPLX(YVPR,YVPI)
       YVS = DCMPLX(YVSR,YVSI)
       YWH = DCMPLX(YWHR,YWHI)
      RETURN
      END

 