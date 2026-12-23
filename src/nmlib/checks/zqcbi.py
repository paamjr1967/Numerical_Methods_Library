from .._rt import _imod, _io, _pow, atan, cos, log10, sin, sqrt
from ..routines.d1mach import d1mach
from ..routines.i1mach import i1mach
from ..routines.zabs import zabs
from ..routines.zbesi import zbesi
from ..routines.zbesk import zbesk
from ..routines.zdiv import zdiv
from ..routines.zwrsk import zwrsk

def zqcbi(_LUN, _KPRINT, _IPASS):
    """Quick check for SLATEC subroutine ZBESI"""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    ZTR_ = [0.0]
    ZTI_ = [0.0]
    IERR_ = [0]
    NZI_ = [0]
    NZK_ = [0]
    NZ1_ = [0]
    NZ2_ = [0]
    CONER = CONEI = CSGNR = CSGNI = CWR = CWI = CYR = CYI = ZR = ZI = ZNR = ZNI = 0.0
    AA = AB = ALIM = ARG = ATOL = AW = CARG = CT = DIG = ELIM = EPS = ER = 0.0
    ERTOL = FILM = FNU = FNUL = GNU = HPI = PI = R = RL = RLT = RM = R1 = 0.0
    R1M4 = R1M5 = R2 = SARG = SLAK = ST = STI = STR = TOL = TS = ZSCR = ZZR = 0.0
    I = ICASE = IL = INU = IPRNT = IR = IT = ITL = K = KK = KODE = K1 = 0
    K2 = LFLG = MFLG = N = NL = N1 = 0
    CKR = [0.0]*302
    CKI = [0.0]*302
    WR = [0.0]*320
    WI = [0.0]*320
    YR = [0.0]*320
    YI = [0.0]*320
    AER = [0.0]*320
    T = [0.0]*320
    KDO = [0]*320
    KEPS = [0]*320
    _j = 0
    if KPRINT >= 2:
        _io.write(LUN, "' QUICK CHECK ROUTINE FOR THE I BESSEL FUNCTION FROM ',      'ZBESI'/", [])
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
    R1 = 2.0*sqrt(FNUL + 1.0)
    if KPRINT >= 2:
        _io.write(LUN, "' PARAMETERS'/                                               5X,'TOL ',8X,'ELIM',8X,'ALIM',8X,'RL  ',8X,'FNUL',8X,'DIG'", [])
        _io.write(LUN, '1X,6D12.4/', [TOL, ELIM, ALIM, RL, FNUL, DIG])
    ZZR = 1.0/TOL
    CONER = 1.0
    CONEI = 0.0
    HPI = 2.0*atan(1.0)
    PI = HPI + HPI
    if 1 != 2:
        NL = 2
        IL = 5
        _r1 = range(1, IL + 1)
        for I in _r1:
            KEPS[I-1] = 0
            KDO[I-1] = 0
        else: I = _r1.start + len(_r1)*_r1.step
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
        KDO[11] = 1
        KEPS[2] = 1
        KEPS[3] = 1
        KEPS[4] = 1
        KEPS[8] = 1
        KEPS[9] = 1
        KEPS[10] = 1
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
        _io.write(LUN, "' CHECKS ACROSS FORMULA BOUNDARIES'", [])
    LFLG = 0
    for ICASE in range(1, 7):
        _r4 = range(1, 3)
        for KODE in _r4:
            _r5 = range(1, NL + 1)
            for N in _r5:
                N1 = N + 2
                for IR in range(1, 4):
                    _p6 = 0
                    while True:
                        if _p6 == 0:
                            _t7 = ICASE
                            if _t7 == 1:
                                _p6 = 50
                                continue
                            if _t7 == 2:
                                _p6 = 60
                                continue
                            if _t7 == 3:
                                _p6 = 70
                                continue
                            if _t7 == 4:
                                _p6 = 80
                                continue
                            if _t7 == 5:
                                _p6 = 90
                                continue
                            if _t7 == 6:
                                _p6 = 100
                                continue
                            _p6 = 50
                        if _p6 == 50:
                            R = (2.0*(3 - IR) + RL*(IR - 1))/2.0
                            GNU = R*R/4.0 - 0.2 - (N - 1)
                            FNU = max(0.0, GNU)
                            _p6 = 110
                            continue
                        if _p6 == 60:
                            R = (RL*(3 - IR) + R2*(IR - 1))/2.0
                            GNU = sqrt(R + R) - 0.2 - (N - 1)
                            FNU = max(0.0, GNU)
                            _p6 = 110
                            continue
                        if _p6 == 70:
                            if R2 >= RM:
                                _j = 220
                                break
                            R = (R2*(3 - IR) + RM*(IR - 1))/2.0
                            GNU = sqrt(R + R) - 0.2 - (N - 1)
                            FNU = max(0.0, GNU)
                            _p6 = 110
                            continue
                        if _p6 == 80:
                            if R1 >= RL:
                                _j = 220
                                break
                            R = (R1*(3 - IR) + RL*(IR - 1))/2.0
                            FNU = FNUL - 0.2 - (N - 1)
                            _p6 = 110
                            continue
                        if _p6 == 90:
                            R = (RL*(3 - IR) + R2*(IR - 1))/2.0
                            FNU = FNUL - 0.2 - (N - 1)
                            _p6 = 110
                            continue
                        if _p6 == 100:
                            if R2 >= RM:
                                _j = 220
                                break
                            R = (R2*(3 - IR) + RM*(IR - 1))/2.0
                            FNU = FNUL - 0.2 - (N - 1)
                            _p6 = 110
                        if _p6 == 110:
                            for IT in range(1, ITL + 1):
                                CT = cos(T[IT-1])
                                ST = sin(T[IT-1])
                                if abs(CT) < ATOL:
                                    CT = 0.0
                                if abs(ST) < ATOL:
                                    ST = 0.0
                                ZR = R*CT
                                ZI = R*ST
                                zbesi(([ZR], 0), ([ZI], 0), ([FNU], 0), ([KODE], 0), ([N1], 0), (YR, 0), (YI, 0), (NZ1_, 0), (IERR_, 0))
                                if NZ1_[0] == 0:
                                    ZNR = ZR
                                    ZNI = ZI
                                    if ZR >= 0.0:
                                        zwrsk(([ZNR], 0), ([ZNI], 0), ([FNU], 0), ([KODE], 0), ([N], 0), (WR, 0), (WI, 0), (NZ2_, 0), (CKR, 0), (CKI, 0), ([TOL], 0), ([ELIM], 0), ([ALIM], 0))
                                        if NZ2_[0] != 0:
                                            continue
                                    else:
                                        ZNR = -ZR
                                        ZNI = -ZI
                                        INU = int(FNU)
                                        ARG = (FNU - INU)*PI
                                        if ZI < 0.0:
                                            ARG = -ARG
                                        CARG = cos(ARG)
                                        SARG = sin(ARG)
                                        CSGNR = CARG
                                        CSGNI = SARG
                                        if _imod(INU, 2) == 1:
                                            CSGNR = -CSGNR
                                            CSGNI = -CSGNI
                                        zwrsk(([ZNR], 0), ([ZNI], 0), ([FNU], 0), ([KODE], 0), ([N], 0), (WR, 0), (WI, 0), (NZ2_, 0), (CKR, 0), (CKI, 0), ([TOL], 0), ([ELIM], 0), ([ALIM], 0))
                                        if NZ2_[0] != 0:
                                            continue
                                        _r8 = range(1, N + 1)
                                        for I in _r8:
                                            STR = WR[I-1]*CSGNR - WI[I-1]*CSGNI
                                            WI[I-1] = WR[I-1]*CSGNI + WI[I-1]*CSGNR
                                            WR[I-1] = STR
                                            CSGNR = -CSGNR
                                            CSGNI = -CSGNI
                                        else: I = _r8.start + len(_r8)*_r8.step
                                    MFLG = 0
                                    _r9 = range(1, N + 1)
                                    for I in _r9:
                                        AB = FNU + I - 1
                                        AA = max(2.0, AB)
                                        ZTR_[0] = WR[I-1]
                                        ZTI_[0] = WI[I-1]
                                        if abs(ZTR_[0]) > 1.0 or abs(ZTI_[0]) > 1.0:
                                            ZSCR = TOL
                                        else:
                                            ZSCR = ZZR
                                        CWR = WR[I-1]*ZSCR
                                        CWI = WI[I-1]*ZSCR
                                        CYR = YR[I-1]*ZSCR
                                        CYI = YI[I-1]*ZSCR
                                        STR = CYR - CWR
                                        STI = CYI - CWI
                                        ER = zabs(([STR], 0), ([STI], 0))
                                        AW = zabs(([CWR], 0), ([CWI], 0))
                                        if AW != 0.0:
                                            if ZR == 0.0:
                                                if abs(ZI) < AA:
                                                    ER = ER/AW
                                                else:
                                                    STR = YR[I-1] - WR[I-1]
                                                    STI = YI[I-1] - WI[I-1]
                                                    ER = zabs(([STR], 0), ([STI], 0))
                                            else:
                                                ER = ER/AW
                                        else:
                                            ER = zabs((YR, I-1), (YI, I-1))
                                        AER[I-1] = ER
                                        if ER > ERTOL:
                                            MFLG = 1
                                    else: I = _r9.start + len(_r9)*_r9.step
                                    if MFLG != 0:
                                        if LFLG == 0:
                                            if KPRINT >= 2:
                                                _io.write(LUN, "/' CASES WHICH UNDERFLOW OR VIOLATE THE ',                   'RELATIVE ERROR TEST'/' WITH ERTOL = ', D12.4/", [ERTOL])
                                                _io.write(LUN, "' INPUT TO ZBESI   Z, FNU, KODE, N'", [])
                                            if KPRINT >= 3:
                                                _io.write(LUN, "' ERROR TEST ON RESULTS FROM ZBESI AND ',                    'ZWRSK   AER(K)'", [])
                                                _io.write(LUN, "' RESULTS FROM ZBESI   NZ1, Y(KK)'/,                         ' RESULTS FROM ZWRSK   NZ2, W(KK)'", [])
                                                _io.write(LUN, "' TEST CASE INDICES   IT, IR, ICASE'/", [])
                                        LFLG = LFLG + 1
                                        if KPRINT >= 2:
                                            _io.write(LUN, "'   INPUT:    Z=',2D12.4,4X,'FNU=',D12.4,4X,                 'KODE=',I3,4X,'N=',I3", [ZR, ZI, FNU, KODE, N])
                                        if KPRINT >= 3:
                                            _io.write(LUN, "'   ERROR:  AER(K)=',4D12.4", [*[_x for K_i in range(1, N + 1) for _x in [AER[K_i-1]]]])
                                            KK = max(NZ1_[0], NZ2_[0]) + 1
                                            KK = min(N, KK)
                                            _io.write(LUN, "' RESULTS:  NZ1=',I3,4X,'Y(KK)=',2D12.4,                     /11X,'NZ2=',I3,4X,'W(KK)=',2D12.4", [NZ1_[0], YR[KK-1], YI[KK-1], NZ2_[0], WR[KK-1], WI[KK-1]])
                                            _io.write(LUN, "'    CASE:   IT=',I3,4X,'IR=',I3,4X,                         'ICASE=',I3/", [IT, IR, ICASE])
                        break
                    if _j: break
                if _j: break
            else: N = _r5.start + len(_r5)*_r5.step
            if _j: break
        else: KODE = _r4.start + len(_r4)*_r4.step
        if _j:
            _j = 0; continue
    if KPRINT >= 2:
        if LFLG == 0:
            _io.write(LUN, "' QUICK CHECKS OK'", [])
        else:
            _io.write(LUN, "' ***',I5,' FAILURE(S) FOR ZBESI CHECKS NEAR FORMULA ',       'BOUNDARIES'", [LFLG])
    IPRNT = 0
    if 1 != 1:
        if KPRINT >= 2:
            _io.write(LUN, "/' CHECKS NEAR UNDERFLOW AND OVERFLOW LIMITS'/", [])
        ZR = 1.4
        ZI = 1.4
        KODE = 1
        N = 20
        _r10 = range(1, 3)
        for I in _r10:
            FNU = 10.2
            while True:
                zbesi(([ZR], 0), ([ZI], 0), ([FNU], 0), ([KODE], 0), ([N], 0), (YR, 0), (YI, 0), (NZI_, 0), (IERR_, 0))
                if NZI_[0] != 0:
                    if NZI_[0] >= 10:
                        FNU = FNU - 1.0
                        continue
                else:
                    FNU = FNU + 5.0
                    continue
                break
            zbesk(([ZR], 0), ([ZI], 0), ([FNU], 0), ([KODE], 0), ([2], 0), (WR, 0), (WI, 0), (NZK_, 0), (IERR_, 0))
            zdiv(([CONER], 0), ([CONEI], 0), ([ZR], 0), ([ZI], 0), (ZTR_, 0), (ZTI_, 0))
            CYR = WR[0]*YR[1] - WI[0]*YI[1]
            CYI = WR[0]*YI[1] + WI[0]*YR[1]
            CWR = WR[1]*YR[0] - WI[1]*YI[0]
            CWI = WR[1]*YI[0] + WI[1]*YR[0]
            CWR = CWR + CYR - ZTR_[0]
            CWI = CWI + CYI - ZTI_[0]
            ER = zabs(([CWR], 0), ([CWI], 0))/zabs((ZTR_, 0), (ZTI_, 0))
            if ER >= ERTOL:
                if IPRNT == 0:
                    if KPRINT >= 2:
                        _io.write(LUN, "' INPUT TO ZBESI   Z, FNU, KODE, N'", [])
                    if KPRINT >= 3:
                        _io.write(LUN, "' COMPARE 1/Z WITH WRONSKIAN(ZBESI(Z,FNU),',                 'ZBESK(Z,FNU))'/", [])
                IPRNT = 1
                if KPRINT >= 2:
                    _io.write(LUN, "' INPUT: Z=',2D12.4,3X,'FNU=',D12.4,3X,'KODE=',I3,           3X,'N=',I3", [ZR, ZI, FNU, KODE, N])
                if KPRINT >= 3:
                    _io.write(LUN, "' RESULTS:',15X,'1/Z=',2D12.4/                               10X,'WRON(ZBESI,ZBESK)=',2D12.4", [ZTR_[0], ZTI_[0], CWR + CYR, CWI + CYI])
                    _io.write(LUN, "' RELATIVE ERROR:',9X,'ER=',D12.4/", [ER])
            RLT = RL + RL
            ZR = RLT
            ZI = 0.0
        else: I = _r10.start + len(_r10)*_r10.step
        ZR = ELIM
        ZI = 0.0
        FNU = 0.0
        while True:
            zbesk(([ZR], 0), ([ZI], 0), ([FNU], 0), ([KODE], 0), ([N], 0), (YR, 0), (YI, 0), (NZK_, 0), (IERR_, 0))
            if NZK_[0] >= 10:
                if NZK_[0] == N:
                    FNU = FNU + 3.0
                else:
                    FNU = FNU + 2.0
                continue
            break
        GNU = FNU + (N - 2)
        zbesi(([ZR], 0), ([ZI], 0), ([GNU], 0), ([KODE], 0), ([2], 0), (WR, 0), (WI, 0), (NZI_, 0), (IERR_, 0))
        zdiv(([CONER], 0), ([CONEI], 0), ([ZR], 0), ([ZI], 0), (ZTR_, 0), (ZTI_, 0))
        CYR = YR[N-2]*WR[1] - YI[N-2]*WI[1]
        CYI = YR[N-2]*WI[1] + YI[N-2]*WR[1]
        CWR = YR[N-1]*WR[0] - YI[N-1]*WI[0]
        CWI = YR[N-1]*WI[0] + YI[N-1]*WR[0]
        CWR = CWR + CYR - ZTR_[0]
        CWI = CWI + CYI - ZTI_[0]
        ER = zabs(([CWR], 0), ([CWI], 0))/zabs((ZTR_, 0), (ZTI_, 0))
        if ER >= ERTOL:
            if IPRNT == 0:
                if KPRINT >= 2:
                    _io.write(LUN, "' INPUT TO ZBESI   Z, FNU, KODE, N'", [])
                if KPRINT >= 3:
                    _io.write(LUN, "' COMPARE 1/Z WITH WRONSKIAN(ZBESI(Z,FNU),',                 'ZBESK(Z,FNU))'/", [])
            IPRNT = 1
            if KPRINT >= 2:
                _io.write(LUN, "' INPUT: Z=',2D12.4,3X,'FNU=',D12.4,3X,'KODE=',I3,           3X,'N=',I3", [ZR, ZI, FNU, KODE, N])
            if KPRINT >= 3:
                _io.write(LUN, "' RESULTS:',15X,'1/Z=',2D12.4/                               10X,'WRON(ZBESI,ZBESK)=',2D12.4", [ZTR_[0], ZTI_[0], CWR + CYR, CWI + CYI])
                _io.write(LUN, "' RELATIVE ERROR:',9X,'ER=',D12.4/", [ER])
        if KPRINT >= 2:
            if IPRNT == 0:
                _io.write(LUN, "' QUICK CHECKS OK'", [])
            else:
                _io.write(LUN, "' ***',5X,'FAILURE(S) FOR ZBESI NEAR UNDERFLOW AND ',        'OVERFLOW LIMITS'", [])
    IPASS_[oIPASS] = 0
    if IPRNT == 0 and LFLG == 0:
        IPASS_[oIPASS] = 1
    if IPASS_[oIPASS] == 1 and KPRINT >= 2:
        _io.write(LUN, "/' ****** ZBESI  PASSED ALL TESTS  ******'/", [])
    if IPASS_[oIPASS] == 0 and KPRINT >= 1:
        _io.write(LUN, "/' ****** ZBESI  FAILED SOME TESTS ******'/", [])
    return
