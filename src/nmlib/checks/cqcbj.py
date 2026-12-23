from .._rt import _io, _pow, atan, cexp, cos, log10, sin
from ..routines.cbesh import cbesh
from ..routines.cbesj import cbesj
from ..routines.i1mach import i1mach
from ..routines.r1mach import r1mach

def cqcbj(_LUN, _KPRINT, _IPASS):
    """Quick check for SLATEC subroutine CBESJ"""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IERR_ = [0]
    NZ_ = [0]
    NZ1_ = [0]
    NZ2_ = [0]
    CHALF = COE1 = COE2 = CW = Z = complex(0.0, 0.0)
    AA = AB = ALIM = ATOL = AV = CC = CT = DD = DIG = ELIM = EPS = ER = 0.0
    ERTOL = FILM = FNU = FNUL = GNU = HPI = PI = R = RL = RM = R1M4 = R1M5 = 0.0
    R2 = SLAK = ST = TOL = TS = XX = YY = 0.0
    I = ICASE = IL = IR = IRB = IT = ITL = K = KK = KODE = K1 = K2 = 0
    LFLG = M = MFLG = N = NL = NU = NUL = 0
    V = [complex(0.0, 0.0)]*320
    W = [complex(0.0, 0.0)]*320
    Y = [complex(0.0, 0.0)]*320
    AER = [0.0]*320
    T = [0.0]*320
    XNU = [0.0]*320
    KDO = [0]*320
    KEPS = [0]*320
    _j = 0
    if KPRINT >= 2:
        _io.write(LUN, "' QUICK CHECK ROUTINE FOR THE J BESSEL FUNCTION FROM ',      'CBESJ'/", [])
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
    if KPRINT >= 2:
        _io.write(LUN, "' PARAMETERS'/                                               5X,'TOL ',8X,'ELIM',8X,'ALIM',8X,'RL  ',8X,'FNUL',8X,'DIG'", [])
        _io.write(LUN, '1X,6E12.4/', [TOL, ELIM, ALIM, RL, FNUL, DIG])
    CHALF = complex(0.5, 0.0)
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
            if KEPS[K-1] == 0:
                TS = T[I-1]
                T[I-1] = TS - EPS
                I = I + 1
                T[I-1] = TS + EPS
            else:
                I = I + 1
    else: K = _r3.start + len(_r3)*_r3.step
    ITL = I - 1
    if KPRINT >= 2:
        _io.write(LUN, "' CHECKS IN THE (Z,FNU) SPACE'/", [])
    LFLG = 0
    for KODE in range(1, 3):
        for N in range(1, NL + 1):
            for NU in range(1, NUL + 1):
                FNU = XNU[NU-1]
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
                                    _j = 230
                                    break
                                R = (R2*(4 - IR) + RM*(IR - 1))/3.0
                                _p4 = 80
                            if _p4 == 80:
                                GNU = FNU + (N - 1)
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
                                    if R >= GNU:
                                        cbesj(([Z], 0), ([FNU], 0), ([KODE], 0), ([N], 0), (V, 0), (NZ_, 0), (IERR_, 0))
                                        if NZ_[0] != 0:
                                            continue
                                        cbesh(([Z], 0), ([FNU], 0), ([KODE], 0), ([1], 0), ([N], 0), (W, 0), (NZ1_, 0), (IERR_, 0))
                                        cbesh(([Z], 0), ([FNU], 0), ([KODE], 0), ([2], 0), ([N], 0), (Y, 0), (NZ2_, 0), (IERR_, 0))
                                        if KODE == 2:
                                            CC = -YY - abs(YY)
                                            if CC > -ALIM:
                                                CW = complex(CC, XX)
                                                COE1 = cexp(CW)
                                            else:
                                                COE1 = complex(0.0, 0.0)
                                            DD = YY - abs(YY)
                                            if DD > -ALIM:
                                                CW = complex(DD, -XX)
                                                COE2 = cexp(CW)
                                            else:
                                                COE2 = complex(0.0, 0.0)
                                            _r6 = range(1, N + 1)
                                            for KK in _r6:
                                                Y[KK-1] = Y[KK-1]*COE2
                                                W[KK-1] = W[KK-1]*COE1
                                            else: KK = _r6.start + len(_r6)*_r6.step
                                    else:
                                        M = N + 16
                                        cbesj(([Z], 0), ([FNU], 0), ([KODE], 0), ([M], 0), (V, 0), (NZ_, 0), (IERR_, 0))
                                        if NZ_[0] > 10:
                                            continue
                                        cbesj(([Z], 0), ([FNU], 0), ([KODE], 0), ([N], 0), (W, 0), (NZ_, 0), (IERR_, 0))
                                        _r7 = range(1, N + 1)
                                        for KK in _r7:
                                            Y[KK-1] = W[KK-1]
                                        else: KK = _r7.start + len(_r7)*_r7.step
                                    MFLG = 0
                                    _r8 = range(1, N + 1)
                                    for I in _r8:
                                        AB = FNU + I - 1
                                        AA = max(2.0, AB)
                                        CW = (W[I-1] + Y[I-1])*CHALF
                                        AV = abs(V[I-1])
                                        ER = abs(CW - V[I-1])
                                        if AV != 0.0:
                                            if YY == 0.0:
                                                if abs(XX) < AA:
                                                    ER = ER/AV
                                            else:
                                                ER = ER/AV
                                        AER[I-1] = ER
                                        if ER > ERTOL:
                                            MFLG = 1
                                    else: I = _r8.start + len(_r8)*_r8.step
                                    if MFLG != 0:
                                        if LFLG == 0:
                                            if KPRINT >= 2:
                                                _io.write(LUN, "' CASES WHICH VIOLATE THE RELATIVE ',                        'ERROR TEST WITH ERTOL=', E12.4/", [ERTOL])
                                                _io.write(LUN, "' INPUT TO CBESJ   Z, FNU, KODE, N'", [])
                                            if KPRINT >= 3:
                                                if R >= GNU:
                                                    _io.write(LUN, "' COMPARE WITH AVERAGE OF H1 AND H2 ',                       'FUNCTIONS FOR THE SAME INPUT'", [])
                                                    _io.write(LUN, "' RESULTS FROM CBESJ    NZ, V(KK)'", [])
                                                    _io.write(LUN, "' RESULTS FROM CBESH   NZ1, W(KK)'", [])
                                                    _io.write(LUN, "' RESULTS FROM CBESH   NZ2, Y(KK)'", [])
                                                else:
                                                    _io.write(LUN, "' RESULTS FROM CBESJ    NZ, W(KK)'", [])
                                                _io.write(LUN, "' TEST CASE INDICES   IR, IT, ICASE'/", [])
                                        LFLG = LFLG + 1
                                        if KPRINT >= 2:
                                            _io.write(LUN, "'   INPUT:   Z=',2E12.4,3X,'FNU=',E12.4,                     3X,'KODE=',I3,3X,'N=',I3", [Z, FNU, KODE, N])
                                        if KPRINT >= 3:
                                            _io.write(LUN, "'   ERROR:   AER(K)=',4E12.4", [*[_x for K_i in range(1, N + 1) for _x in [AER[K_i-1]]]])
                                            if R >= GNU:
                                                KK = max(NZ1_[0], NZ2_[0]) + 1
                                                KK = min(N, KK)
                                                _io.write(LUN, "' RESULTS:   NZ=',I3,3X,'V(KK)=',2E12.4", [NZ_[0], V[KK-1]])
                                                _io.write(LUN, "' RESULTS:  NZ1=',I3,3X,'W(KK)=',2E12.4", [NZ1_[0], W[KK-1]])
                                                _io.write(LUN, "' RESULTS:  NZ2=',I3,3X,'Y(KK)=',2E12.4", [NZ2_[0], Y[KK-1]])
                                            else:
                                                KK = N - NZ_[0]
                                                _io.write(LUN, "' RESULTS:   NZ=',I3,3X,'W(KK)=',2E12.4", [NZ_[0], W[KK-1]])
                                            _io.write(LUN, "'    CASE:  IR=',I3,3X,'IT=',I3,3X,                          'ICASE=',I3/", [IR, IT, ICASE])
                            break
                        if _j: break
                    if _j:
                        _j = 0; continue
    if KPRINT >= 2:
        if LFLG == 0:
            _io.write(LUN, "' QUICK CHECKS OK'", [])
        else:
            _io.write(LUN, "' ***',I5,' FAILURE(S) FOR CBESJ IN THE (Z,FNU)',            ' PLANE'", [LFLG])
    IPASS_[oIPASS] = 0
    if LFLG == 0:
        IPASS_[oIPASS] = 1
    if IPASS_[oIPASS] == 1 and KPRINT >= 2:
        _io.write(LUN, "/' ****** CBESJ  PASSED ALL TESTS  ******'/", [])
    if IPASS_[oIPASS] == 0 and KPRINT >= 1:
        _io.write(LUN, "/' ****** CBESJ  FAILED SOME TESTS ******'/", [])
    return
