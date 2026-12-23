from .._rt import _common, _io, exp, sqrt
from ..routines.d1mach import d1mach
from ..routines.dexint import dexint
from .dfein import dfein
from ..routines.dgaus8 import dgaus8

C_DFEINX = _common('DFEINX', 3)

def deg8ck(_LUN, _KPRINT, _IPASS):
    """Quick check for DEXINT and DGAUS8."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IERR_ = [0]
    NZ_ = [0]
    ANS_ = [0.0]
    ATOL_ = [0.0]
    I = ICASE = IE = II = IK = IX = IY = K = KE = KK = KODE = KX = 0
    M = N = NM = 0
    BB = ER = EX = SIG = SUM = TOL = T1 = T2 = 0.0
    FATAL = False
    EN = [0.0]*304
    XX = [0.0]*305
    Y = [0.0]*304
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if KPRINT >= 2:
                _io.write(LUN, "'1' / ' QUICK CHECK FOR DEXINT AND DGAUS8' /", [])
            IPASS_[oIPASS] = 1
            TOL = sqrt(max(d1mach(([4], 0)), 1e-18))
            for KODE in range(1, 3):
                IK = KODE - 1
                C_DFEINX[2] = float(IK)
                _r2 = range(1, 26, 8)
                for N in _r2:
                    _r3 = range(1, 5)
                    for M in _r3:
                        NM = N + M - 1
                        for IX in range(1, 26, 8):
                            _p4 = 0
                            while True:
                                if _p4 == 0:
                                    C_DFEINX[0] = IX - 0.2
                                    dexint((C_DFEINX, 0), ([N], 0), ([KODE], 0), ([M], 0), ([TOL], 0), (EN, 0), (NZ_, 0), (IERR_, 0))
                                    KX = int(C_DFEINX[0] + 0.5)
                                    if KX == 0:
                                        KX = 1
                                    ICASE = 1
                                    C_DFEINX[1] = float(N)
                                    if not KX <= N:
                                        ICASE = 2
                                        C_DFEINX[1] = float(NM)
                                        if KX >= NM:
                                            _p4 = 10
                                            continue
                                        ICASE = 3
                                        C_DFEINX[1] = float(KX)
                                    _p4 = 10
                                if _p4 == 10:
                                    SIG = 3.0/C_DFEINX[0]
                                    T2 = 1.0
                                    SUM = 0.0
                                    while True:
                                        T1 = T2
                                        T2 = T2 + SIG
                                        ATOL_[0] = TOL
                                        dgaus8(dfein, ([T1], 0), ([T2], 0), (ATOL_, 0), (ANS_, 0), (IERR_, 0))
                                        SUM = SUM + ANS_[0]
                                        if not abs(ANS_[0]) < abs(SUM)*TOL:
                                            continue
                                        break
                                    EX = 1.0
                                    if KODE == 1:
                                        EX = exp(-C_DFEINX[0])
                                    BB = C_DFEINX[1]
                                    if ICASE == 3:
                                        IY = KX - N + 1
                                        Y[IY-1] = SUM
                                        KE = M - IY
                                        IE = IY - 1
                                        KK = IY
                                        II = IY
                                    else:
                                        if ICASE == 2:
                                            Y[M-1] = SUM
                                            if M == 1:
                                                _p4 = 100
                                                continue
                                            IE = M - 1
                                            II = M
                                            _p4 = 80
                                            continue
                                        Y[0] = SUM
                                        if M == 1:
                                            _p4 = 100
                                            continue
                                        KE = M - 1
                                        KK = 1
                                    _r5 = range(1, KE + 1)
                                    for K in _r5:
                                        Y[KK] = (EX - C_DFEINX[0]*Y[KK-1])/BB
                                        BB = BB + 1.0
                                        KK = KK + 1
                                    else: K = _r5.start + len(_r5)*_r5.step
                                    if ICASE != 3:
                                        _p4 = 100
                                        continue
                                    _p4 = 80
                                if _p4 == 80:
                                    BB = C_DFEINX[1] - 1.0
                                    for I in range(1, IE + 1):
                                        Y[II-2] = (EX - BB*Y[II-1])/C_DFEINX[0]
                                        BB = BB - 1.0
                                        II = II - 1
                                    _p4 = 100
                                if _p4 == 100:
                                    for I in range(1, M + 1):
                                        ER = abs((Y[I-1] - EN[I-1])/Y[I-1])
                                        if ER > TOL:
                                            _io.write(LUN, "// ' ERROR IN DEG8CK COMPARISON TEST' /", [])
                                            IPASS_[oIPASS] = 0
                                            _p1 = 160
                                            _j = 160
                                            break
                                    if _j: break
                                break
                            if _j: break
                        if _j: break
                    else: M = _r3.start + len(_r3)*_r3.step
                    if _j: break
                else: N = _r2.start + len(_r2)*_r2.step
                if _j: break
            if _j:
                _j = 0; continue
            _p1 = 160
        if _p1 == 160:
            FATAL = False
            if KPRINT >= 3:
                _io.write(LUN, "/ ' TRIGGER 6 ERROR CONDITIONS' /", [])
            XX[0] = 1.0
            XX[1] = 1.0
            XX[2] = 1.0
            XX[3] = 1.0
            XX[4] = 0.01
            for I in range(1, 6):
                XX[I-1] = -XX[I-1]
                K = int(XX[1])
                N = int(XX[2])
                M = int(XX[3])
                dexint((XX, I-1), ([N], 0), ([K], 0), ([M], 0), (XX, 4), (EN, 0), (NZ_, 0), (IERR_, 0))
                if IERR_[0] != 1:
                    IPASS_[oIPASS] = 0
                    FATAL = True
                    _io.write(LUN, "' Error occurred with DO index I =', I2", [I])
                XX[I-1] = -XX[I-1]
            C_DFEINX[0] = 0.0
            TOL = 0.01
            dexint((C_DFEINX, 0), ([1], 0), ([1], 0), ([1], 0), ([TOL], 0), (EN, 0), (NZ_, 0), (IERR_, 0))
            if IERR_[0] != 1:
                IPASS_[oIPASS] = 0
                FATAL = True
                _io.write(LUN, "' Error occurred with X = 0.0'", [])
            if FATAL:
                if KPRINT >= 2:
                    _io.write(LUN, "/' AT LEAST ONE INCORRECT ARGUMENT TEST FAILED'", [])
            else:
                if KPRINT >= 3:
                    _io.write(LUN, "/' ALL INCORRECT ARGUMENT TESTS PASSED'", [])
            if IPASS_[oIPASS] == 1 and KPRINT >= 2:
                _io.write(LUN, "/ ' *********DEXINT AND DGAUS8 PASSED ALL TESTS*********'", [])
            if IPASS_[oIPASS] == 0 and KPRINT >= 1:
                _io.write(LUN, "/ ' *********DEXINT OR DGAUS8 FAILED SOME TESTS*********'", [])
            return
        break
