from .._rt import _io, _pow, atan, cos, log, log10, sin
from ..routines.d1mach import d1mach
from ..routines.i1mach import i1mach
from ..routines.zabs import zabs
from ..routines.zairy import zairy
from ..routines.zbiry import zbiry
from ..routines.zexp import zexp
from ..routines.zsqrt import zsqrt

def zqcai(_LUN, _KPRINT, _IPASS):
    """Quick check for SLATEC subroutines ZAIRY, ZBIRY"""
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
    NZ3_ = [0]
    NZ4_ = [0]
    CON1R = CON1I = CON2R = CON2I = CON3R = CON3I = CWR = CWI = CYR = CYI = ZR = ZI = 0.0
    ZRR = ZRI = AA = AB = ACW = ACY = ALIM = ARG = ATOL = AV = AZRR = A1 = 0.0
    A2 = CT = C23 = DIG = ELIM = EPS = ER = ERTOL = FILM = FNUL = FPI = HPI = 0.0
    PI = PI3 = PTR = R = RL = RM = RPI = RTPI = R1M4 = R1M5 = SLAK = SPI = 0.0
    ST = TOL = TPI = TPI3 = TS = 0.0
    I = ICASE = ICL = IL = IR = IRB = IRSET = IT = ITL = K = KODE = K1 = 0
    K2 = LFLG = 0
    WR = [0.0]*320
    WI = [0.0]*320
    YR = [0.0]*320
    YI = [0.0]*320
    T = [0.0]*320
    KDO = [0]*320
    KEPS = [0]*320
    if KPRINT >= 2:
        _io.write(LUN, "' QUICK CHECK ROUTINE FOR THE AIRY FUNCTIONS FROM ',         'ZAIRY AND ZBIRY'/", [])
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
    SLAK = 3.0 + 4.0*(-log10(TOL) - 7.0)/11.0
    SLAK = max(SLAK, 3.0)
    ERTOL = TOL*_pow(10.0, SLAK)
    RL = 1.2*DIG + 3.0
    RM = 0.5*(ALIM + ELIM)
    RM = min(RM, 200.0)
    RM = max(RM, RL + 10.0)
    FNUL = 10.0 + 6.0*(DIG - 3.0)
    if KPRINT >= 2:
        _io.write(LUN, "' PARAMETERS'/                                               5X,'TOL ',8X,'ELIM',8X,'ALIM',8X,'RL  ',8X,'FNUL',8X,'DIG'", [])
        _io.write(LUN, '6D12.4/', [TOL, ELIM, ALIM, RL, FNUL, DIG])
    FPI = atan(1.0)
    HPI = FPI + FPI
    PI = HPI + HPI
    TPI = PI + PI
    RPI = 1.0/PI
    TPI3 = TPI/3.0
    SPI = PI/6.0
    PI3 = SPI + SPI
    RTPI = 1.0/TPI
    A1 = RTPI*cos(SPI)
    A2 = RTPI*sin(SPI)
    CON1R = cos(TPI3)
    CON1I = sin(TPI3)
    CON2R = A1
    CON2I = -A2
    CON3R = RPI
    CON3I = 0.0
    C23 = 0.6666666666666666
    if 1 != 2:
        ICL = 1
        IL = 5
        _r1 = range(1, IL + 1)
        for I in _r1:
            KDO[I-1] = 0
            KEPS[I-1] = 0
        else: I = _r1.start + len(_r1)*_r1.step
    else:
        ICL = 2
        IL = 7
        _r2 = range(1, IL + 1)
        for I in _r2:
            KDO[I-1] = 0
            KEPS[I-1] = 0
        else: I = _r2.start + len(_r2)*_r2.step
        KEPS[1] = 1
        KEPS[2] = 1
        KEPS[4] = 1
        KEPS[5] = 1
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
            I = I + 1
    else: K = _r3.start + len(_r3)*_r3.step
    ITL = I - 1
    if KPRINT >= 2:
        _io.write(LUN, "' CHECKS IN THE Z PLANE'/", [])
    LFLG = 0
    for ICASE in range(1, ICL + 1):
        for KODE in range(1, 3):
            for IRSET in range(1, 4):
                IRB = min(IRSET, 2)
                for IR in range(IRB, 5):
                    _p4 = 0
                    while True:
                        if _p4 == 0:
                            _t5 = IRSET
                            if _t5 == 1:
                                _p4 = 40
                                continue
                            if _t5 == 2:
                                _p4 = 50
                                continue
                            if _t5 == 3:
                                _p4 = 60
                                continue
                            _p4 = 40
                        if _p4 == 40:
                            R = 2.0*(IR - 1)/3.0
                            _p4 = 70
                            continue
                        if _p4 == 50:
                            R = (2.0*(4 - IR) + RL*(IR - 1))/3.0
                            _p4 = 70
                            continue
                        if _p4 == 60:
                            R = (RL*(4 - IR) + RM*(IR - 1))/3.0
                            _p4 = 70
                        if _p4 == 70:
                            for IT in range(1, ITL + 1):
                                CT = cos(T[IT-1])
                                ST = sin(T[IT-1])
                                if abs(CT) < ATOL:
                                    CT = 0.0
                                if abs(ST) < ATOL:
                                    ST = 0.0
                                ZR = R*CT
                                ZI = R*ST
                                zsqrt(([ZR], 0), ([ZI], 0), (STR_, 0), (STI_, 0))
                                PTR = (ZR*STR_[0] - ZI*STI_[0])*C23
                                ZRI = (ZR*STI_[0] + ZI*STR_[0])*C23
                                ZRR = PTR
                                AZRR = abs(ZRR)
                                if AZRR != 0.0:
                                    ARG = -AZRR - 0.5*log(AZRR) + 0.226
                                    ARG = ARG + ARG
                                    if ARG < -ELIM:
                                        continue
                                zairy(([ZR], 0), ([ZI], 0), ([0], 0), ([KODE], 0), (YR, 0), (YI, 0), (NZ1_, 0), (IERR_, 0))
                                zairy(([ZR], 0), ([ZI], 0), ([1], 0), ([KODE], 0), (YR, 1), (YI, 1), (NZ2_, 0), (IERR_, 0))
                                if ICASE == 1:
                                    zbiry(([ZR], 0), ([ZI], 0), ([0], 0), ([KODE], 0), (WR, 0), (WI, 0), (IERR_, 0))
                                    zbiry(([ZR], 0), ([ZI], 0), ([1], 0), ([KODE], 0), (WR, 1), (WI, 1), (IERR_, 0))
                                    if KODE == 2:
                                        CVR_[0] = AZRR - ZRR
                                        CVI_[0] = -ZRI
                                        zexp((CVR_, 0), (CVI_, 0), (CVR_, 0), (CVI_, 0))
                                        STR_[0] = WR[0]*CVR_[0] - WI[0]*CVI_[0]
                                        WI[0] = WR[0]*CVI_[0] + WI[0]*CVR_[0]
                                        WR[0] = STR_[0]
                                        STR_[0] = WR[1]*CVR_[0] - WI[1]*CVI_[0]
                                        WI[1] = WR[1]*CVI_[0] + WI[1]*CVR_[0]
                                        WR[1] = STR_[0]
                                    CVR_[0] = CON3R
                                    CVI_[0] = CON3I
                                else:
                                    CVR_[0] = ZR*CON1R - ZI*CON1I
                                    CVI_[0] = ZR*CON1I + ZI*CON1R
                                    zairy((CVR_, 0), (CVI_, 0), ([0], 0), ([KODE], 0), (WR, 0), (WI, 0), (NZ3_, 0), (IERR_, 0))
                                    zairy((CVR_, 0), (CVI_, 0), ([1], 0), ([KODE], 0), (WR, 1), (WI, 1), (NZ4_, 0), (IERR_, 0))
                                    if KODE == 2:
                                        if T[IT-1] >= PI3:
                                            CVR_[0] = ZRR + ZRR
                                            CVI_[0] = ZRI + ZRI
                                            zexp(([-CVR_[0]], 0), ([-CVI_[0]], 0), (CVR_, 0), (CVI_, 0))
                                            STR_[0] = WR[0]*CVR_[0] - WI[0]*CVI_[0]
                                            WI[0] = WR[0]*CVI_[0] + WI[0]*CVR_[0]
                                            WR[0] = STR_[0]
                                            STR_[0] = WR[1]*CVR_[0] - WI[1]*CVI_[0]
                                            WI[1] = WR[1]*CVI_[0] + WI[1]*CVR_[0]
                                            WR[1] = STR_[0]
                                    STR_[0] = WR[1]*CON1R - WI[1]*CON1I
                                    WI[1] = WR[1]*CON1I + WI[1]*CON1R
                                    WR[1] = STR_[0]
                                    CVR_[0] = CON2R
                                    CVI_[0] = CON2I
                                AV = zabs((CVR_, 0), (CVI_, 0))
                                CWR = YR[0]*WR[1] - YI[0]*WI[1]
                                CWI = YR[0]*WI[1] + YI[0]*WR[1]
                                CYR = YR[1]*WR[0] - YI[1]*WI[0]
                                CYI = YR[1]*WI[0] + YI[1]*WR[0]
                                CYR = CWR - CYR - CVR_[0]
                                CYI = CWI - CYI - CVI_[0]
                                ACY = zabs((YR, 0), (YI, 0))*zabs((WR, 1), (WI, 1))
                                ACW = zabs((WR, 0), (WI, 0))*zabs((YR, 1), (YI, 1))
                                AV = max(ACW, ACY, AV)
                                ER = zabs(([CYR], 0), ([CYI], 0))/AV
                                if ER >= ERTOL:
                                    if LFLG == 0:
                                        if KPRINT >= 2:
                                            _io.write(LUN, "' CASES WHICH VIOLATE THE RELATIVE ERROR',                   ' TEST WITH ERTOL = ', D12.4/", [ERTOL])
                                            _io.write(LUN, "' INPUT TO ZAIRY AND ERROR'", [])
                                        if KPRINT >= 3:
                                            _io.write(LUN, "' COMPARISON VALUE AND WRONSKIAN'", [])
                                            _io.write(LUN, "' RESULTS FROM ZAIRY AND/OR ZBIRY'", [])
                                            _io.write(LUN, "' TEST CASE INDICES'/", [])
                                    LFLG = 1
                                    if KPRINT >= 2:
                                        _io.write(LUN, "12X,'INPUT:    Z=',2D12.4,5X,'ERROR:   ER=',                 D12.4", [ZR, ZI, ER])
                                    if KPRINT >= 3:
                                        _io.write(LUN, "' COMPARISON VALUE:   CV=',2D12.4/                           8X,'WRONSKIAN:   CY=',2D12.4", [CVR_[0], CVI_[0], CYR, CYI])
                                        _io.write(LUN, "10X,'RESULTS:  NZ1=',I3,4X,'Y(1)=',2D12.4/                   20X,'NZ2=',I3,4X,'Y(2)=',2D12.4", [NZ1_[0], YR[0], YI[0], NZ2_[0], YR[1], YI[1]])
                                        if ICASE == 1:
                                            _io.write(LUN, "31X,'W(1)=',2D12.4/31X,'W(2)=',2D12.4", [WR[0], WI[0], WR[1], WI[1]])
                                        else:
                                            _io.write(LUN, "20X,'NZ3=',I3,4X,'W(1)=',2D12.4/                             20X,'NZ4=',I3,4X,'W(2)=',2D12.4", [NZ3_[0], WR[0], WI[0], NZ4_[0], WR[1], WI[1]])
                                        _io.write(LUN, "13X,'CASE:   IT=',I3,4X,'IR=',I3,4X,                         'IRSET=',I3,4X,'ICASE=',I3,4X/", [IT, IR, IRSET, ICASE])
                        break
    if KPRINT >= 2:
        if LFLG == 0:
            _io.write(LUN, "' QUICK CHECKS OK'", [])
        else:
            _io.write(LUN, "' ***',5X,'FAILURE(S) FOR ZAIRY IN THE Z PLANE'", [])
    IPASS_[oIPASS] = 0
    if LFLG == 0:
        IPASS_[oIPASS] = 1
    if IPASS_[oIPASS] == 1 and KPRINT >= 2:
        _io.write(LUN, "/' ****** ZAIRY  PASSED ALL TESTS  ******'/", [])
    if IPASS_[oIPASS] == 0 and KPRINT >= 1:
        _io.write(LUN, "/' ****** ZAIRY  FAILED SOME TESTS ******'/", [])
    return
