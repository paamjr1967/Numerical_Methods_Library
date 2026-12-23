from .._rt import _io, _pow, atan, cexp, cos, csqrt, log, log10, sin
from ..routines.cairy import cairy
from ..routines.cbiry import cbiry
from ..routines.i1mach import i1mach
from ..routines.r1mach import r1mach

def cqcai(_LUN, _KPRINT, _IPASS):
    """Quick check for SLATEC subroutines CAIRY, CBIRY"""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IERR_ = [0]
    NZ1_ = [0]
    NZ2_ = [0]
    NZ3_ = [0]
    NZ4_ = [0]
    CON1 = CON2 = CON3 = CV = CW = CY = Z = ZR = complex(0.0, 0.0)
    AA = AB = ACW = ACY = ALIM = ARG = ARZR = ATOL = AV = A1 = A2 = CT = 0.0
    C23 = DIG = ELIM = EPS = ER = ERTOL = FILM = FNUL = FPI = HPI = PI = PI3 = 0.0
    R = RL = RM = RPI = RTPI = RZR = R1M4 = R1M5 = SLAK = SPI = ST = TOL = 0.0
    TPI = TPI3 = TS = 0.0
    I = ICASE = ICL = IL = IR = IRB = IRSET = IT = ITL = K = KODE = K1 = 0
    K2 = LFLG = 0
    W = [complex(0.0, 0.0)]*320
    Y = [complex(0.0, 0.0)]*320
    T = [0.0]*320
    KDO = [0]*320
    KEPS = [0]*320
    if KPRINT >= 2:
        _io.write(LUN, "' QUICK CHECK ROUTINE FOR THE AIRY FUNCTIONS FROM ',         'CAIRY AND CBIRY'/", [])
    R1M4 = r1mach(([4], 0))
    TOL = max(R1M4, 1e-18)
    ATOL = 100.0*TOL
    AA = -log10(R1M4)
    K1 = i1mach(([12], 0))
    K2 = i1mach(([13], 0))
    R1M5 = r1mach(([5], 0))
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
        _io.write(LUN, '6E12.4/', [TOL, ELIM, ALIM, RL, FNUL, DIG])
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
    CON1 = complex(cos(TPI3), sin(TPI3))
    CON2 = complex(A1, -A2)
    CON3 = complex(RPI, 0.0)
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
                                Z = complex(R*CT, R*ST)
                                ZR = complex(C23, 0.0)*Z*csqrt(Z)
                                RZR = ZR.real
                                ARZR = abs(RZR)
                                if ARZR != 0.0:
                                    ARG = -ARZR - 0.5*log(ARZR) + 0.226
                                    ARG = ARG + ARG
                                    if ARG < -ELIM:
                                        continue
                                cairy(([Z], 0), ([0], 0), ([KODE], 0), (Y, 0), (NZ1_, 0), (IERR_, 0))
                                cairy(([Z], 0), ([1], 0), ([KODE], 0), (Y, 1), (NZ2_, 0), (IERR_, 0))
                                if ICASE == 1:
                                    cbiry(([Z], 0), ([0], 0), ([KODE], 0), (W, 0), (IERR_, 0))
                                    cbiry(([Z], 0), ([1], 0), ([KODE], 0), (W, 1), (IERR_, 0))
                                    if KODE == 2:
                                        CV = complex(ARZR, 0.0) - ZR
                                        CV = cexp(CV)
                                        W[0] = W[0]*CV
                                        W[1] = W[1]*CV
                                    CV = CON3
                                else:
                                    CV = Z*CON1
                                    cairy(([CV], 0), ([0], 0), ([KODE], 0), (W, 0), (NZ3_, 0), (IERR_, 0))
                                    cairy(([CV], 0), ([1], 0), ([KODE], 0), (W, 1), (NZ4_, 0), (IERR_, 0))
                                    if KODE == 2:
                                        if T[IT-1] >= PI3:
                                            CV = ZR + ZR
                                            CV = cexp(-CV)
                                            W[0] = W[0]*CV
                                            W[1] = W[1]*CV
                                    W[1] = W[1]*CON1
                                    CV = CON2
                                AV = abs(CV)
                                CW = Y[0]*W[1]
                                CY = Y[1]*W[0]
                                CY = CW - CY - CV
                                ACY = abs(Y[0])*abs(W[1])
                                ACW = abs(W[0])*abs(Y[1])
                                AV = max(ACW, ACY, AV)
                                ER = abs(CY)/AV
                                if ER >= ERTOL:
                                    if LFLG == 0:
                                        if KPRINT >= 2:
                                            _io.write(LUN, "' CASES WHICH VIOLATE THE RELATIVE ERROR',                   ' TEST WITH ERTOL = ', E12.4/", [ERTOL])
                                            _io.write(LUN, "' INPUT TO CAIRY AND ERROR'", [])
                                        if KPRINT >= 3:
                                            _io.write(LUN, "' COMPARISON VALUE AND WRONSKIAN'", [])
                                            _io.write(LUN, "' RESULTS FROM CAIRY AND/OR CBIRY'", [])
                                            _io.write(LUN, "' TEST CASE INDICES'/", [])
                                    LFLG = 1
                                    if KPRINT >= 2:
                                        _io.write(LUN, "12X,'INPUT:    Z=',2E12.4,5X,'ERROR:   ER=',                 E12.4", [Z, ER])
                                    if KPRINT >= 3:
                                        _io.write(LUN, "' COMPARISON VALUE:   CV=',2E12.4/                           8X,'WRONSKIAN:   CY=',2E12.4", [CV, CY])
                                        _io.write(LUN, "10X,'RESULTS:  NZ1=',I3,4X,'Y(1)=',2E12.4/                   20X,'NZ2=',I3,4X,'Y(2)=',2E12.4", [NZ1_[0], Y[0], NZ2_[0], Y[1]])
                                        if ICASE == 1:
                                            _io.write(LUN, "31X,'W(1)=',2E12.4/31X,'W(2)=',2E12.4", [W[0], W[1]])
                                        else:
                                            _io.write(LUN, "20X,'NZ3=',I3,4X,'W(1)=',2E12.4/                             20X,'NZ4=',I3,4X,'W(2)=',2E12.4", [NZ3_[0], W[0], NZ4_[0], W[1]])
                                        _io.write(LUN, "13X,'CASE:   IT=',I3,4X,'IR=',I3,4X,                         'IRSET=',I3,4X,'ICASE=',I3,4X/", [IT, IR, IRSET, ICASE])
                        break
    if KPRINT >= 2:
        if LFLG == 0:
            _io.write(LUN, "' QUICK CHECKS OK'", [])
        else:
            _io.write(LUN, "' ***',5X,'FAILURE(S) FOR CAIRY IN THE Z PLANE'", [])
    IPASS_[oIPASS] = 0
    if LFLG == 0:
        IPASS_[oIPASS] = 1
    if IPASS_[oIPASS] == 1 and KPRINT >= 2:
        _io.write(LUN, "/' ****** CAIRY  PASSED ALL TESTS  ******'/", [])
    if IPASS_[oIPASS] == 0 and KPRINT >= 1:
        _io.write(LUN, "/' ****** CAIRY  FAILED SOME TESTS ******'/", [])
    return
