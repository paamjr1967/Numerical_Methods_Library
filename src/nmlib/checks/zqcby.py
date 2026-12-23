from .._rt import _imod, _io, _pow, atan, cos, log10, sin
from ..routines.d1mach import d1mach
from ..routines.i1mach import i1mach
from ..routines.zabs import zabs
from ..routines.zbesi import zbesi
from ..routines.zbesk import zbesk
from ..routines.zbesy import zbesy
from ..routines.zexp import zexp

CIPR = [1.0, 0.0, -1.0, 0.0]
CIPI = [0.0, 1.0, 0.0, -1.0]

def zqcby(_LUN, _KPRINT, _IPASS):
    """Quick check for SLATEC subroutine ZBESY"""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    STI_ = [0.0]
    STR_ = [0.0]
    IERR_ = [0]
    NZ_ = [0]
    NZ1_ = [0]
    NZ2_ = [0]
    COE1R = COE1I = COE2R = COE2I = CSGNR = CSGNI = CSPNR = CSPNI = CWR = CWI = ZR = ZI = 0.0
    ZNR = ZNI = AA = AB = AI = ALIM = AR = ARG = ATOL = AV = CC = CT = 0.0
    DIG = ELIM = EPS = ER = ERTOL = FFNU = FILM = FNU = FNUL = HPI = PI = PTR = 0.0
    R = RHPI = RL = RM = R1M4 = R1M5 = R2 = SLAK = ST = TOL = TS = 0.0
    I = ICASE = IFNU = IL = IR = IRB = IT = ITL = I4 = K = KK = KODE = 0
    K1 = K2 = LFLG = MFLG = N = NL = NU = NUL = 0
    CWRKR = [0.0]*320
    CWRKI = [0.0]*320
    VR = [0.0]*320
    VI = [0.0]*320
    WR = [0.0]*320
    WI = [0.0]*320
    YR = [0.0]*320
    YI = [0.0]*320
    AER = [0.0]*320
    T = [0.0]*320
    XNU = [0.0]*320
    KDO = [0]*320
    KEPS = [0]*320
    _j = 0
    if KPRINT >= 2:
        _io.write(LUN, "' QUICK CHECK ROUTINE FOR THE Y BESSEL FUNCTION FROM ',     'ZBESY'/", [])
    R1M4 = d1mach(([4], 0))
    TOL = max(R1M4, 1e-18)
    ATOL = 100.0*TOL
    AA = -log10(R1M4)
    K1 = i1mach(([12], 0))
    K2 = i1mach(([13], 0))
    R1M5 = d1mach(([5], 0))
    K = min(abs(K1), abs(K2))
    ELIM = 2.303*(K*R1M5 - 3.0)
    AB = AA*2.303
    ALIM = ELIM + max(-AB, -41.45)
    DIG = min(AA, 18.0)
    FNUL = 10.0 + 6.0*(DIG - 3.0)
    RL = 1.2*DIG + 3.0
    SLAK = 3.0 + 4.0*(-log10(TOL) - 7.0)/11.0
    SLAK = max(SLAK, 3.0)
    ERTOL = TOL*_pow(10.0, SLAK)
    RM = 0.5*(ALIM + ELIM)
    RM = min(RM, 200.0)
    RM = max(RM, RL + 10.0)
    R2 = min(RM, FNUL)
    if KPRINT >= 2:
        _io.write(LUN, "' PARAMETERS'/                                               5X,'TOL ',8X,'ELIM',8X,'ALIM',8X,'RL  ',8X,'FNUL',8X,'DIG'", [])
        _io.write(LUN, '1X,6D12.4/', [TOL, ELIM, ALIM, RL, FNUL, DIG])
    HPI = 2.0*atan(1.0)
    RHPI = 1.0/HPI
    PI = HPI + HPI
    if 1 != 2:
        NL = 2
        IL = 5
        _r1 = range(1, IL + 1)
        for I in _r1:
            KEPS[I-1] = 0
            KDO[I-1] = 0
        else: I = _r1.start + len(_r1)*_r1.step
        KDO[4] = 1
        NUL = 5
        XNU[0] = 0.0
        XNU[1] = 1.0
        XNU[2] = 2.0
        XNU[3] = 0.5*FNUL
        XNU[4] = FNUL + 1.2
    else:
        NL = 4
        IL = 13
        _r2 = range(1, IL + 1)
        for I in _r2:
            KDO[I-1] = 0
            KEPS[I-1] = 0
        else: I = _r2.start + len(_r2)*_r2.step
        KDO[1] = 1
        KDO[5] = 1
        KDO[7] = 1
        KDO[10] = 1
        KDO[11] = 1
        KDO[12] = 1
        KEPS[2] = 1
        KEPS[3] = 1
        KEPS[4] = 1
        KEPS[8] = 1
        NUL = 6
        XNU[0] = 0.0
        XNU[1] = 0.6
        XNU[2] = 1.3
        XNU[3] = 2.0
        XNU[4] = 0.5*FNUL
        XNU[5] = FNUL + 1.2
    I = 2
    EPS = 0.01
    FILM = float(IL - 1)
    T[0] = -PI + EPS
    _r3 = range(2, IL + 1)
    for K in _r3:
        if KDO[K-1] == 0:
            T[I-1] = PI*(-IL + 2*K - 1)/FILM
            if KEPS[K-1] != 0:
                TS = T[I-1]
                T[I-1] = TS - EPS
                I = I + 1
                T[I-1] = TS + EPS
            else:
                I = I + 1
    else: K = _r3.start + len(_r3)*_r3.step
    ITL = I - 1
    if KPRINT >= 2:
        _io.write(LUN, "' CHECKS IN THE (Z,FNU) SPACE'", [])
    LFLG = 0
    for KODE in range(1, 3):
        for N in range(1, NL + 1):
            for NU in range(1, NUL + 1):
                FNU = XNU[NU-1]
                IFNU = int(FNU)
                FFNU = FNU - IFNU
                ARG = HPI*FFNU
                CSGNR = cos(ARG)
                CSGNI = sin(ARG)
                I4 = _imod(IFNU, 4) + 1
                STR_[0] = CSGNR*CIPR[I4-1] - CSGNI*CIPI[I4-1]
                CSGNI = CSGNR*CIPI[I4-1] + CSGNI*CIPR[I4-1]
                CSGNR = STR_[0]
                CSPNR = CSGNR*RHPI
                CSPNI = -(CSGNI*RHPI)
                STR_[0] = -CSGNI
                CSGNI = CSGNR
                CSGNR = STR_[0]
                for ICASE in range(1, 4):
                    IRB = min(2, ICASE)
                    for IR in range(IRB, 5):
                        _p4 = 0
                        while True:
                            if _p4 == 0:
                                _t5 = ICASE
                                if _t5 == 1:
                                    _p4 = 50
                                    continue
                                if _t5 == 2:
                                    _p4 = 60
                                    continue
                                if _t5 == 3:
                                    _p4 = 70
                                    continue
                                _p4 = 50
                            if _p4 == 50:
                                R = (EPS*(4 - IR) + 2.0*(IR - 1))/3.0
                                _p4 = 80
                                continue
                            if _p4 == 60:
                                R = (2.0*(4 - IR) + R2*(IR - 1))/3.0
                                _p4 = 80
                                continue
                            if _p4 == 70:
                                if R2 >= RM:
                                    _j = 160
                                    break
                                R = (R2*(4 - IR) + RM*(IR - 1))/3.0
                                _p4 = 80
                            if _p4 == 80:
                                for IT in range(1, ITL + 1):
                                    CT = cos(T[IT-1])
                                    ST = sin(T[IT-1])
                                    if abs(CT) < ATOL:
                                        CT = 0.0
                                    if abs(ST) < ATOL:
                                        ST = 0.0
                                    ZR = R*CT
                                    ZI = R*ST
                                    zbesi(([ZR], 0), ([ZI], 0), ([FNU], 0), ([KODE], 0), ([N], 0), (WR, 0), (WI, 0), (NZ2_, 0), (IERR_, 0))
                                    if NZ2_[0] == 0:
                                        zbesk(([ZR], 0), ([ZI], 0), ([FNU], 0), ([KODE], 0), ([N], 0), (YR, 0), (YI, 0), (NZ1_, 0), (IERR_, 0))
                                        if NZ1_[0] != 0:
                                            continue
                                        ZNR = -ZI
                                        ZNI = ZR
                                        zbesy(([ZNR], 0), ([ZNI], 0), ([FNU], 0), ([KODE], 0), ([N], 0), (VR, 0), (VI, 0), (NZ_, 0), (CWRKR, 0), (CWRKI, 0), (IERR_, 0))
                                        if NZ_[0] != 0:
                                            continue
                                        COE1R = CSGNR
                                        COE1I = CSGNI
                                        COE2R = CSPNR
                                        COE2I = CSPNI
                                        if KODE == 2:
                                            CC = -ZR - abs(ZR)
                                            if CC > -ALIM:
                                                ZNR = CC
                                                ZNI = -ZI
                                                zexp(([ZNR], 0), ([ZNI], 0), (STR_, 0), (STI_, 0))
                                                PTR = STR_[0]*COE2R - STI_[0]*COE2I
                                                COE2I = STR_[0]*COE2I + STI_[0]*COE2R
                                                COE2R = PTR
                                            else:
                                                COE2R = 0.0
                                                COE2I = 0.0
                                                continue
                                        _r6 = range(1, N + 1)
                                        for KK in _r6:
                                            STR_[0] = YR[KK-1]*COE2R - YI[KK-1]*COE2I
                                            YI[KK-1] = YR[KK-1]*COE2I + YI[KK-1]*COE2R
                                            YR[KK-1] = STR_[0]
                                            STR_[0] = WR[KK-1]*COE1R - WI[KK-1]*COE1I
                                            WI[KK-1] = WR[KK-1]*COE1I + WI[KK-1]*COE1R
                                            WR[KK-1] = STR_[0]
                                            STR_[0] = -COE1I
                                            COE1I = COE1R
                                            COE1R = STR_[0]
                                            STR_[0] = COE2I
                                            COE2I = -COE2R
                                            COE2R = STR_[0]
                                        else: KK = _r6.start + len(_r6)*_r6.step
                                        MFLG = 0
                                        _r7 = range(1, N + 1)
                                        for I in _r7:
                                            AB = FNU + I - 1
                                            AA = max(0.5, AB)
                                            CWR = WR[I-1] - YR[I-1]
                                            CWI = WI[I-1] - YI[I-1]
                                            AV = zabs((VR, I-1), (VI, I-1))
                                            AR = CWR - VR[I-1]
                                            AI = CWI - VI[I-1]
                                            ER = zabs(([AR], 0), ([AI], 0))
                                            if AV != 0.0:
                                                if ZNI == 0.0:
                                                    if ZNR > 0.0:
                                                        if abs(ZNR) < AA:
                                                            ER = ER/AV
                                                    else:
                                                        if abs(FFNU - 0.5) < 0.125:
                                                            if abs(ZNR) < AA:
                                                                ER = ER/AV
                                                        else:
                                                            ER = ER/AV
                                                else:
                                                    ER = ER/AV
                                            AER[I-1] = ER
                                            if ER > ERTOL:
                                                MFLG = 1
                                        else: I = _r7.start + len(_r7)*_r7.step
                                        if MFLG != 0:
                                            if LFLG == 0:
                                                if KPRINT >= 2:
                                                    _io.write(LUN, "/' CASES WHICH VIOLATE THE RELATIVE ',                        'ERROR TEST WITH ERTOL = ',D12.4/", [ERTOL])
                                                    _io.write(LUN, "' INPUT TO ZBESY   ZN, FNU, KODE, N'", [])
                                                if KPRINT >= 3:
                                                    _io.write(LUN, "' COMPARE Y(ZN,FNU) WITH COE1*I(Z,FNU)',                     '-COE2*K(Z,FNU)'", [])
                                                    _io.write(LUN, "' Z = ZN*EXP(-i*PI/2)'/                                      ' COE1 = EXP(i*(FNU+1)*PI/2)  ',                                  ' COE2 = (2/PI)*EXP(-i*FNU*PI/2)'", [])
                                                    _io.write(LUN, "' RESULTS FROM ZBESY   V(KK)'/                               9X,'FROM ZBESI   W(KK)'/                                          9X,'FROM ZBESK   Y(KK)'", [])
                                                    _io.write(LUN, "' TEST CASE INDICES   IR, IT, ICASE'/", [])
                                            LFLG = LFLG + 1
                                            if KPRINT >= 2:
                                                _io.write(LUN, "'   INPUT:   ZN=',2D12.4,3X,'FNU=',D12.4,                    3X,'KODE=',I3,3X,'N=',I3", [ZNR, ZNI, FNU, KODE, N])
                                            if KPRINT >= 3:
                                                _io.write(LUN, "'   ERROR:   AER(K)=',4D12.4", [*[_x for K_i in range(1, N + 1) for _x in [AER[K_i-1]]]])
                                                _io.write(LUN, "12X,'Z=',2D12.4/12X,'COE1=',2D12.4,3X,                       'COE2=',2D12.4", [ZR, ZI, COE1R, COE1I, COE2R, COE2R])
                                                KK = max(NZ1_[0], NZ2_[0]) + 1
                                                KK = min(N, KK)
                                                _io.write(LUN, "' RESULTS:   V(KK)=',2D12.4/                                 12X,'W(KK)=',2D12.4/12X,'Y(KK)=',2D12.4", [VR[KK-1], VI[KK-1], WR[KK-1], WI[KK-1], YR[KK-1], YI[KK-1]])
                                                _io.write(LUN, "'    CASE:   IR=',I3,3X,'IT=',I3,3X,                         'ICASE=',I3/", [IR, IT, ICASE])
                            break
                        if _j: break
                    if _j:
                        _j = 0; continue
    if KPRINT >= 2:
        if LFLG == 0:
            _io.write(LUN, "' QUICK CHECKS OK'", [])
        else:
            _io.write(LUN, "' ***',I5,' FAILURE(S) FOR ZBESY IN THE (Z,FNU) ',           'PLANE'", [LFLG])
    IPASS_[oIPASS] = 0
    if LFLG == 0:
        IPASS_[oIPASS] = 1
    if IPASS_[oIPASS] == 1 and KPRINT >= 2:
        _io.write(LUN, "/' ****** ZBESY  PASSED ALL TESTS  ******'/", [])
    if IPASS_[oIPASS] == 0 and KPRINT >= 1:
        _io.write(LUN, "/' ****** ZBESY  FAILED SOME TESTS ******'/", [])
    return
