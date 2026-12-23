from .._rt import _imod, _io, _pow, atan, cos, log10, sin, sqrt
from ..routines.cbesi import cbesi
from ..routines.cbesk import cbesk
from ..routines.cwrsk import cwrsk
from ..routines.i1mach import i1mach
from ..routines.r1mach import r1mach

def cqcbi(_LUN, _KPRINT, _IPASS):
    """Quick check for SLATEC subroutine CBESI"""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IERR_ = [0]
    NZI_ = [0]
    NZK_ = [0]
    NZ1_ = [0]
    NZ2_ = [0]
    CONE = CSGN = CW = CY = Z = ZN = ZSC = ZT = ZZ = complex(0.0, 0.0)
    AA = AB = ALIM = ARG = ATOL = AW = CARG = CT = DIG = ELIM = EPS = ER = 0.0
    ERTOL = FILM = FNU = FNUL = GNU = HPI = PI = R = RL = RLT = RM = R1 = 0.0
    R1M4 = R1M5 = R2 = SARG = SLAK = ST = TOL = TS = XX = YY = 0.0
    I = ICASE = IL = INU = IPRNT = IR = IT = ITL = K = KK = KODE = K1 = 0
    K2 = LFLG = MFLG = N = NL = N1 = 0
    CK = [complex(0.0, 0.0)]*302
    W = [complex(0.0, 0.0)]*320
    Y = [complex(0.0, 0.0)]*320
    AER = [0.0]*320
    T = [0.0]*320
    KDO = [0]*320
    KEPS = [0]*320
    _j = 0
    if KPRINT >= 2:
        _io.write(LUN, "' QUICK CHECK ROUTINE FOR THE I BESSEL FUNCTION FROM ',      'CBESI'/", [])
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
        _io.write(LUN, '1X,6E12.4/', [TOL, ELIM, ALIM, RL, FNUL, DIG])
    ZZ = complex(1.0/TOL, 0.0)
    CONE = complex(1.0, 0.0)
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
                                Z = complex(R*CT, R*ST)
                                XX = Z.real
                                YY = Z.imag
                                cbesi(([Z], 0), ([FNU], 0), ([KODE], 0), ([N1], 0), (Y, 0), (NZ1_, 0), (IERR_, 0))
                                if NZ1_[0] == 0:
                                    ZN = Z
                                    if XX >= 0.0:
                                        cwrsk(([ZN], 0), ([FNU], 0), ([KODE], 0), ([N], 0), (W, 0), (NZ2_, 0), (CK, 0), ([TOL], 0), ([ELIM], 0), ([ALIM], 0))
                                        if NZ2_[0] != 0:
                                            continue
                                    else:
                                        ZN = -Z
                                        INU = int(FNU)
                                        ARG = (FNU - INU)*PI
                                        if YY < 0.0:
                                            ARG = -ARG
                                        CARG = cos(ARG)
                                        SARG = sin(ARG)
                                        CSGN = complex(CARG, SARG)
                                        if _imod(INU, 2) == 1:
                                            CSGN = -CSGN
                                        cwrsk(([ZN], 0), ([FNU], 0), ([KODE], 0), ([N], 0), (W, 0), (NZ2_, 0), (CK, 0), ([TOL], 0), ([ELIM], 0), ([ALIM], 0))
                                        if NZ2_[0] != 0:
                                            continue
                                        _r8 = range(1, N + 1)
                                        for I in _r8:
                                            W[I-1] = W[I-1]*CSGN
                                            CSGN = -CSGN
                                        else: I = _r8.start + len(_r8)*_r8.step
                                    MFLG = 0
                                    _r9 = range(1, N + 1)
                                    for I in _r9:
                                        AB = FNU + I - 1
                                        AA = max(2.0, AB)
                                        ZT = W[I-1]
                                        if abs(ZT) > 1.0:
                                            ZSC = complex(TOL, 0.0)
                                        else:
                                            ZSC = ZZ
                                        CW = W[I-1]*ZSC
                                        CY = Y[I-1]*ZSC
                                        ER = abs(CY - CW)
                                        AW = abs(CW)
                                        if AW != 0.0:
                                            if XX == 0.0:
                                                if abs(YY) < AA:
                                                    ER = ER/AW
                                                else:
                                                    ER = abs(W[I-1] - Y[I-1])
                                            else:
                                                ER = ER/AW
                                        else:
                                            ER = abs(Y[I-1])
                                        AER[I-1] = ER
                                        if ER >= ERTOL:
                                            MFLG = 1
                                    else: I = _r9.start + len(_r9)*_r9.step
                                    if MFLG != 0:
                                        if LFLG == 0:
                                            if KPRINT >= 2:
                                                _io.write(LUN, "/' CASES WHICH UNDERFLOW OR VIOLATE THE ',                   'RELATIVE ERROR TEST'/' WITH ERTOL = ', E12.4/", [ERTOL])
                                                _io.write(LUN, "' INPUT TO CBESI   Z, FNU, KODE, N'", [])
                                            if KPRINT >= 3:
                                                _io.write(LUN, "' ERROR TEST ON RESULTS FROM CBESI AND ',                    'CWRSK   AER(K)'", [])
                                                _io.write(LUN, "' RESULTS FROM CBESI   NZ1, Y(KK)'/,                         ' RESULTS FROM CWRSK   NZ2, W(KK)'", [])
                                                _io.write(LUN, "' TEST CASE INDICES   IT, IR, ICASE'/", [])
                                        LFLG = LFLG + 1
                                        if KPRINT >= 2:
                                            _io.write(LUN, "'   INPUT:    Z=',2E12.4,4X,'FNU=',E12.4,4X,                 'KODE=',I3,4X,'N=',I3", [Z, FNU, KODE, N])
                                        if KPRINT >= 3:
                                            _io.write(LUN, "'   ERROR:  AER(K)=',4E12.4", [*[_x for K_i in range(1, N + 1) for _x in [AER[K_i-1]]]])
                                            KK = max(NZ1_[0], NZ2_[0]) + 1
                                            KK = min(N, KK)
                                            _io.write(LUN, "' RESULTS:  NZ1=',I3,4X,'Y(KK)=',2E12.4,                     /11X,'NZ2=',I3,4X,'W(KK)=',2E12.4", [NZ1_[0], Y[KK-1], NZ2_[0], W[KK-1]])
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
            _io.write(LUN, "' ***',I5,' FAILURE(S) FOR CBESI CHECKS NEAR FORMULA ',       'BOUNDARIES'", [LFLG])
    IPRNT = 0
    if 1 != 1:
        if KPRINT >= 2:
            _io.write(LUN, "/' CHECKS NEAR UNDERFLOW AND OVERFLOW LIMITS'/", [])
        Z = complex(1.4, 1.4)
        KODE = 1
        N = 20
        _r10 = range(1, 3)
        for I in _r10:
            FNU = 10.2
            while True:
                cbesi(([Z], 0), ([FNU], 0), ([KODE], 0), ([N], 0), (Y, 0), (NZI_, 0), (IERR_, 0))
                if NZI_[0] != 0:
                    if NZI_[0] >= 10:
                        FNU = FNU - 1.0
                        continue
                else:
                    FNU = FNU + 5.0
                    continue
                break
            cbesk(([Z], 0), ([FNU], 0), ([KODE], 0), ([2], 0), (W, 0), (NZK_, 0), (IERR_, 0))
            ZT = CONE/Z
            CY = W[0]*Y[1]
            CW = W[1]*Y[0]
            CW = CW + CY - ZT
            ER = abs(CW)/abs(ZT)
            if ER >= ERTOL:
                if IPRNT == 0:
                    if KPRINT >= 2:
                        _io.write(LUN, "' INPUT TO CBESI   Z, FNU, KODE, N'", [])
                    if KPRINT >= 3:
                        _io.write(LUN, "' COMPARE 1/Z WITH WRONSKIAN(CBESI(Z,FNU),',                 'CBESK(Z,FNU))'/", [])
                IPRNT = 1
                if KPRINT >= 2:
                    _io.write(LUN, "' INPUT: Z=',2E12.4,3X,'FNU=',E12.4,3X,'KODE=',I3,           3X,'N=',I3", [Z, FNU, KODE, N])
                if KPRINT >= 3:
                    _io.write(LUN, "' RESULTS:',15X,'1/Z=',2E12.4/                               10X,'WRON(CBESI,CBESK)=',2E12.4", [ZT, CW + CY])
                    _io.write(LUN, "' RELATIVE ERROR:',9X,'ER=',E12.4/", [ER])
            RLT = RL + RL
            Z = complex(RLT, 0.0)
        else: I = _r10.start + len(_r10)*_r10.step
        Z = complex(ELIM, 0.0)
        FNU = 0.0
        while True:
            cbesk(([Z], 0), ([FNU], 0), ([KODE], 0), ([N], 0), (Y, 0), (NZK_, 0), (IERR_, 0))
            if NZK_[0] >= 10:
                if NZK_[0] == N:
                    FNU = FNU + 3.0
                else:
                    FNU = FNU + 2.0
                continue
            break
        GNU = FNU + (N - 2)
        cbesi(([Z], 0), ([GNU], 0), ([KODE], 0), ([2], 0), (W, 0), (NZI_, 0), (IERR_, 0))
        ZT = CONE/Z
        CY = Y[N-2]*W[1]
        CW = Y[N-1]*W[0]
        CW = CW + CY - ZT
        ER = abs(CW)/abs(ZT)
        if ER >= ERTOL:
            if IPRNT == 0:
                if KPRINT >= 2:
                    _io.write(LUN, "' INPUT TO CBESI   Z, FNU, KODE, N'", [])
                if KPRINT >= 3:
                    _io.write(LUN, "' COMPARE 1/Z WITH WRONSKIAN(CBESI(Z,FNU),',                 'CBESK(Z,FNU))'/", [])
            IPRNT = 1
            if KPRINT >= 2:
                _io.write(LUN, "' INPUT: Z=',2E12.4,3X,'FNU=',E12.4,3X,'KODE=',I3,           3X,'N=',I3", [Z, FNU, KODE, N])
            if KPRINT >= 3:
                _io.write(LUN, "' RESULTS:',15X,'1/Z=',2E12.4/                               10X,'WRON(CBESI,CBESK)=',2E12.4", [ZT, CW + CY])
                _io.write(LUN, "' RELATIVE ERROR:',9X,'ER=',E12.4/", [ER])
        if KPRINT >= 2:
            if IPRNT == 0:
                _io.write(LUN, "' QUICK CHECKS OK'", [])
            else:
                _io.write(LUN, "' ***',5X,'FAILURE(S) FOR CBESI NEAR UNDERFLOW AND ',        'OVERFLOW LIMITS'", [])
    IPASS_[oIPASS] = 0
    if IPRNT == 0 and LFLG == 0:
        IPASS_[oIPASS] = 1
    if IPASS_[oIPASS] == 1 and KPRINT >= 2:
        _io.write(LUN, "/' ****** CBESI  PASSED ALL TESTS  ******'/", [])
    if IPASS_[oIPASS] == 0 and KPRINT >= 1:
        _io.write(LUN, "/' ****** CBESI  FAILED SOME TESTS ******'/", [])
    return
