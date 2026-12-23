from .._rt import _io, _pow, atan, cos, log10, sin
from ..routines.d1mach import d1mach
from ..routines.i1mach import i1mach
from ..routines.zabs import zabs
from ..routines.zbesh import zbesh
from ..routines.zbesj import zbesj
from ..routines.zexp import zexp

def zqcbj(_LUN, _KPRINT, _IPASS):
    """Quick check for SLATEC subroutine ZBESJ"""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    COE1R_ = [0.0]
    COE1I_ = [0.0]
    COE2R_ = [0.0]
    COE2I_ = [0.0]
    IERR_ = [0]
    NZ_ = [0]
    NZ1_ = [0]
    NZ2_ = [0]
    CWR = CWI = HALFR = HALFI = ZR = ZI = AA = AB = AI = ALIM = AR = ATOL = 0.0
    AV = CC = CT = DD = DIG = ELIM = EPS = ER = ERTOL = FILM = FNU = FNUL = 0.0
    GNU = HPI = PI = R = RL = RM = R1M4 = R1M5 = R2 = SLAK = ST = STR = 0.0
    TOL = TS = 0.0
    I = ICASE = IL = IR = IRB = IT = ITL = K = KK = KODE = K1 = K2 = 0
    LFLG = M = MFLG = N = NL = NU = NUL = 0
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
        _io.write(LUN, "' QUICK CHECK ROUTINE FOR THE J BESSEL FUNCTION FROM ',      'ZBESJ'/", [])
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
    HALFR = 0.5
    HALFI = 0.0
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
                                    ZR = R*CT
                                    ZI = R*ST
                                    if R >= GNU:
                                        zbesj(([ZR], 0), ([ZI], 0), ([FNU], 0), ([KODE], 0), ([N], 0), (VR, 0), (VI, 0), (NZ_, 0), (IERR_, 0))
                                        if NZ_[0] != 0:
                                            continue
                                        zbesh(([ZR], 0), ([ZI], 0), ([FNU], 0), ([KODE], 0), ([1], 0), ([N], 0), (WR, 0), (WI, 0), (NZ1_, 0), (IERR_, 0))
                                        zbesh(([ZR], 0), ([ZI], 0), ([FNU], 0), ([KODE], 0), ([2], 0), ([N], 0), (YR, 0), (YI, 0), (NZ2_, 0), (IERR_, 0))
                                        if KODE == 2:
                                            CC = -ZI - abs(ZI)
                                            if CC > -ALIM:
                                                CWR = CC
                                                CWI = ZR
                                                zexp(([CWR], 0), ([CWI], 0), (COE1R_, 0), (COE1I_, 0))
                                            else:
                                                COE1R_[0] = 0.0
                                                COE1I_[0] = 0.0
                                            DD = ZI - abs(ZI)
                                            if DD > -ALIM:
                                                CWR = DD
                                                CWI = -ZR
                                                zexp(([CWR], 0), ([CWI], 0), (COE2R_, 0), (COE2I_, 0))
                                            else:
                                                COE2R_[0] = 0.0
                                                COE2I_[0] = 0.0
                                            _r6 = range(1, N + 1)
                                            for KK in _r6:
                                                STR = YR[KK-1]*COE2R_[0] - YI[KK-1]*COE2I_[0]
                                                YI[KK-1] = YR[KK-1]*COE2I_[0] + YI[KK-1]*COE2R_[0]
                                                YR[KK-1] = STR
                                                STR = WR[KK-1]*COE1R_[0] - WI[KK-1]*COE1I_[0]
                                                WI[KK-1] = WR[KK-1]*COE1I_[0] + WI[KK-1]*COE1R_[0]
                                                WR[KK-1] = STR
                                            else: KK = _r6.start + len(_r6)*_r6.step
                                    else:
                                        M = N + 16
                                        zbesj(([ZR], 0), ([ZI], 0), ([FNU], 0), ([KODE], 0), ([M], 0), (VR, 0), (VI, 0), (NZ_, 0), (IERR_, 0))
                                        if NZ_[0] > 10:
                                            continue
                                        zbesj(([ZR], 0), ([ZI], 0), ([FNU], 0), ([KODE], 0), ([N], 0), (WR, 0), (WI, 0), (NZ_, 0), (IERR_, 0))
                                        _r7 = range(1, N + 1)
                                        for KK in _r7:
                                            YR[KK-1] = WR[KK-1]
                                            YI[KK-1] = WI[KK-1]
                                        else: KK = _r7.start + len(_r7)*_r7.step
                                    MFLG = 0
                                    _r8 = range(1, N + 1)
                                    for I in _r8:
                                        AB = FNU + I - 1
                                        AA = max(2.0, AB)
                                        CWR = (WR[I-1] + YR[I-1])*HALFR - (WI[I-1] + YI[I-1])*HALFI
                                        CWI = (WR[I-1] + YR[I-1])*HALFI + (WI[I-1] + YI[I-1])*HALFR
                                        AV = zabs((VR, I-1), (VI, I-1))
                                        AR = CWR - VR[I-1]
                                        AI = CWI - VI[I-1]
                                        ER = zabs(([AR], 0), ([AI], 0))
                                        if AV != 0.0:
                                            if ZI == 0.0:
                                                if abs(ZR) < AA:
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
                                                _io.write(LUN, "' CASES WHICH VIOLATE THE RELATIVE ',                        'ERROR TEST WITH ERTOL=', D12.4/", [ERTOL])
                                                _io.write(LUN, "' INPUT TO ZBESJ   Z, FNU, KODE, N'", [])
                                            if KPRINT >= 3:
                                                if R >= GNU:
                                                    _io.write(LUN, "' COMPARE WITH AVERAGE OF H1 AND H2 ',                       'FUNCTIONS FOR THE SAME INPUT'", [])
                                                    _io.write(LUN, "' RESULTS FROM ZBESJ    NZ, V(KK)'", [])
                                                    _io.write(LUN, "' RESULTS FROM ZBESH   NZ1, W(KK)'", [])
                                                    _io.write(LUN, "' RESULTS FROM ZBESH   NZ2, Y(KK)'", [])
                                                else:
                                                    _io.write(LUN, "' RESULTS FROM ZBESJ    NZ, W(KK)'", [])
                                                _io.write(LUN, "' TEST CASE INDICES   IR, IT, ICASE'/", [])
                                        LFLG = LFLG + 1
                                        if KPRINT >= 2:
                                            _io.write(LUN, "'   INPUT:   Z=',2D12.4,3X,'FNU=',D12.4,                     3X,'KODE=',I3,3X,'N=',I3", [ZR, ZI, FNU, KODE, N])
                                        if KPRINT >= 3:
                                            _io.write(LUN, "'   ERROR:   AER(K)=',4D12.4", [*[_x for K_i in range(1, N + 1) for _x in [AER[K_i-1]]]])
                                            if R >= GNU:
                                                KK = max(NZ1_[0], NZ2_[0]) + 1
                                                KK = min(N, KK)
                                                _io.write(LUN, "' RESULTS:   NZ=',I3,3X,'V(KK)=',2D12.4", [NZ_[0], VR[KK-1], VI[KK-1]])
                                                _io.write(LUN, "' RESULTS:  NZ1=',I3,3X,'W(KK)=',2D12.4", [NZ1_[0], WR[KK-1], WI[KK-1]])
                                                _io.write(LUN, "' RESULTS:  NZ2=',I3,3X,'Y(KK)=',2D12.4", [NZ2_[0], YR[KK-1], YI[KK-1]])
                                            else:
                                                KK = N - NZ_[0]
                                                _io.write(LUN, "' RESULTS:   NZ=',I3,3X,'W(KK)=',2D12.4", [NZ_[0], WR[KK-1], WI[KK-1]])
                                            _io.write(LUN, "'    CASE:  IR=',I3,3X,'IT=',I3,3X,                          'ICASE=',I3/", [IR, IT, ICASE])
                            break
                        if _j: break
                    if _j:
                        _j = 0; continue
    if KPRINT >= 2:
        if LFLG == 0:
            _io.write(LUN, "' QUICK CHECKS OK'", [])
        else:
            _io.write(LUN, "' ***',I5,' FAILURE(S) FOR ZBESJ IN THE (Z,FNU)',            ' PLANE'", [LFLG])
    IPASS_[oIPASS] = 0
    if LFLG == 0:
        IPASS_[oIPASS] = 1
    if IPASS_[oIPASS] == 1 and KPRINT >= 2:
        _io.write(LUN, "/' ****** ZBESJ  PASSED ALL TESTS  ******'/", [])
    if IPASS_[oIPASS] == 0 and KPRINT >= 1:
        _io.write(LUN, "/' ****** ZBESJ  FAILED SOME TESTS ******'/", [])
    return
