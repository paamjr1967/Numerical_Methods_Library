from .._rt import _imod, _io, _pow, atan, cos, log10, sin
from ..routines.d1mach import d1mach
from ..routines.i1mach import i1mach
from ..routines.zabs import zabs
from ..routines.zbesi import zbesi
from ..routines.zbesk import zbesk
from ..routines.zdiv import zdiv
from ..routines.zexp import zexp

def zqcbk(_LUN, _KPRINT, _IPASS):
    """Quick check for SLATEC subroutine ZBESK"""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    CVR_ = [0.0]
    CVI_ = [0.0]
    STI_ = [0.0]
    STR_ = [0.0]
    IERR_ = [0]
    NZ1_ = [0]
    NZ2_ = [0]
    CONER = CONEI = CSGNR = CSGNI = CWR = CWI = CYR = CYI = ZR = ZI = ZNR = ZNI = 0.0
    AA = AB = ALIM = ARG = ATOL = AXX = CT = DIG = ELIM = EPS = ER = ERTOL = 0.0
    FFNU = FILM = FNU = FNUL = HPI = PI = R = RL = RM = R1M4 = R1M5 = R2 = 0.0
    SLAK = ST = TOL = TS = 0.0
    I = ICASE = IFNU = IL = IR = IRB = IT = ITL = K = KK = KODE = K1 = 0
    K2 = LFLG = MFLG = N = NL = NU = NUL = N1 = 0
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
        _io.write(LUN, "' QUICK CHECK ROUTINE FOR THE K BESSEL FUNCTION FROM ',      'ZBESK'/", [])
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
        NUL = 5
        XNU[0] = 0.0
        XNU[1] = 1.0
        XNU[2] = 2.0
        XNU[3] = 0.5*FNUL
        XNU[4] = FNUL + 1.1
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
        NUL = 6
        XNU[0] = 0.0
        XNU[1] = 0.6
        XNU[2] = 1.3
        XNU[3] = 2.0
        XNU[4] = 0.5*FNUL
        XNU[5] = FNUL + 1.1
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
            N1 = N + 1
            for NU in range(1, NUL + 1):
                FNU = XNU[NU-1]
                IFNU = int(FNU)
                FFNU = FNU - IFNU
                ARG = PI*FFNU
                CSGNR = cos(ARG)
                CSGNI = sin(ARG)
                if _imod(IFNU, 2) == 1:
                    CSGNR = -CSGNR
                    CSGNI = -CSGNI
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
                                    _j = 170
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
                                    zbesi(([ZR], 0), ([ZI], 0), ([FNU], 0), ([KODE], 0), ([N1], 0), (WR, 0), (WI, 0), (NZ2_, 0), (IERR_, 0))
                                    if NZ2_[0] == 0:
                                        if ICASE == 1 or CT >= 0.0:
                                            zbesk(([ZR], 0), ([ZI], 0), ([FNU], 0), ([KODE], 0), ([N1], 0), (YR, 0), (YI, 0), (NZ1_, 0), (IERR_, 0))
                                            zdiv(([CONER], 0), ([CONEI], 0), ([ZR], 0), ([ZI], 0), (CVR_, 0), (CVI_, 0))
                                            if KODE == 2:
                                                AXX = abs(ZR)
                                                ZNR = -AXX
                                                ZNI = 0.0
                                                CVR_[0] = ZNR + ZR
                                                CVI_[0] = ZNI + ZI
                                                zexp((CVR_, 0), (CVI_, 0), (STR_, 0), (STI_, 0))
                                                zdiv((STR_, 0), (STI_, 0), ([ZR], 0), ([ZI], 0), (CVR_, 0), (CVI_, 0))
                                        else:
                                            ZNR = -ZR
                                            ZNI = -ZI
                                            zbesk(([ZNR], 0), ([ZNI], 0), ([FNU], 0), ([KODE], 0), ([N1], 0), (YR, 0), (YI, 0), (NZ1_, 0), (IERR_, 0))
                                            ZNR = CSGNR
                                            ZNI = CSGNI
                                            if ST > 0.0 or ST == 0.0 and CT < 0.0:
                                                ZNI = -ZNI
                                            _r6 = range(1, N1 + 1)
                                            for KK in _r6:
                                                STR_[0] = YR[KK-1]*ZNR - YI[KK-1]*ZNI
                                                YI[KK-1] = YR[KK-1]*ZNI + YI[KK-1]*ZNR
                                                YR[KK-1] = STR_[0]
                                                ZNR = -ZNR
                                                ZNI = -ZNI
                                            else: KK = _r6.start + len(_r6)*_r6.step
                                            zdiv(([CONER], 0), ([CONEI], 0), ([ZR], 0), ([ZI], 0), (CVR_, 0), (CVI_, 0))
                                            if KODE == 2:
                                                AXX = abs(ZR)
                                                ZNR = -AXX
                                                ZNI = 0.0
                                                CVR_[0] = ZNR - ZR
                                                CVI_[0] = ZNI - ZI
                                                zexp((CVR_, 0), (CVI_, 0), (STR_, 0), (STI_, 0))
                                                zdiv((STR_, 0), (STI_, 0), ([ZR], 0), ([ZI], 0), (CVR_, 0), (CVI_, 0))
                                        MFLG = 0
                                        _r7 = range(1, N + 1)
                                        for I in _r7:
                                            CWR = WR[I-1]*YR[I] - WI[I-1]*YI[I]
                                            CWI = WR[I-1]*YI[I] + WI[I-1]*YR[I]
                                            CYR = WR[I]*YR[I-1] - WI[I]*YI[I-1]
                                            CYI = WR[I]*YI[I-1] + WI[I]*YR[I-1]
                                            CYR = CYR + CWR - CVR_[0]
                                            CYI = CYI + CWI - CVI_[0]
                                            ER = zabs(([CYR], 0), ([CYI], 0))/zabs((CVR_, 0), (CVI_, 0))
                                            AER[I-1] = ER
                                            if ER > ERTOL:
                                                MFLG = 1
                                        else: I = _r7.start + len(_r7)*_r7.step
                                        if MFLG != 0:
                                            if LFLG == 0:
                                                if KPRINT >= 2:
                                                    _io.write(LUN, "/' CASES WHICH OR VIOLATE THE RELATIVE',                     ' ERROR TEST WITH ERTOL = ',D12.4/", [ERTOL])
                                                    _io.write(LUN, "' INPUT TO ZBESK   Z, FNU, KODE, N'", [])
                                                if KPRINT >= 3:
                                                    _io.write(LUN, "' ERROR TEST ON THE WRONSKIAN OF ',                          'ZBESI(Z,FNU) AND ZBESK(Z,FNU)'", [])
                                                    _io.write(LUN, "' RESULTS FROM ZBESK   NZ1, Y(KK)'/,                         ' RESULTS FROM ZBESI   NZ2, W(KK)'", [])
                                                    _io.write(LUN, "' TEST CASE INDICES   IT, IR, ICASE'/", [])
                                            LFLG = LFLG + 1
                                            if KPRINT >= 2:
                                                _io.write(LUN, "'   INPUT:    Z=',2D12.4,4X,'FNU=',D12.4,                    4X,'KODE=',I3,4X,'N=',I3", [ZR, ZI, FNU, KODE, N])
                                            if KPRINT >= 3:
                                                _io.write(LUN, "'   ERROR:  AER(K)=',4D12.4", [*[_x for K_i in range(1, N + 1) for _x in [AER[K_i-1]]]])
                                                KK = max(NZ1_[0], NZ2_[0]) + 1
                                                KK = min(N, KK)
                                                _io.write(LUN, "' RESULTS:  NZ1=',I3,4X,'Y(KK)=',2D12.4,                     /11X,'NZ2=',I3,4X,'W(KK)=',2D12.4", [NZ1_[0], YR[KK-1], YI[KK-1], NZ2_[0], WR[KK-1], WI[KK-1]])
                                                _io.write(LUN, "'    CASE:   IT=',I3,4X,'IR=',I3,4X,                         'ICASE=',I3/", [IT, IR, ICASE])
                            break
                        if _j: break
                    if _j:
                        _j = 0; continue
    if KPRINT >= 2:
        if LFLG == 0:
            _io.write(LUN, "' QUICK CHECKS OK'", [])
        else:
            _io.write(LUN, "' ***',I5,' FAILURE(S) FOR ZBESK NEAR FORMULA ',             'BOUNDARIES'", [LFLG])
    IPASS_[oIPASS] = 0
    if LFLG == 0:
        IPASS_[oIPASS] = 1
    if IPASS_[oIPASS] == 1 and KPRINT >= 2:
        _io.write(LUN, "/' ****** ZBESK  PASSED ALL TESTS  ******'/", [])
    if IPASS_[oIPASS] == 0 and KPRINT >= 1:
        _io.write(LUN, "/' ****** ZBESK  FAILED SOME TESTS ******'/", [])
    return
