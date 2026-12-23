from .._rt import _io, exp
from ..routines.ddassl import ddassl
from .ddjac1 import ddjac1
from .ddjac2 import ddjac2
from .ddres1 import ddres1
from .ddres2 import ddres2
from .dedit2 import dedit2

DTOUT = 1.0
TOUT1 = 1.0

def ddasqc(_LUN, _KPRINT, _IPASS):
    """Quick check for SLATEC routine DDASSL."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IDID_ = [0]
    ATOL_ = [0.0]
    ERM_ = [0.0]
    RTOL_ = [0.0]
    T_ = [0.0]
    I = IRES = J190 = J290 = LIW = LRW = ML = MU = NEQ = NERR = NFE = NJE = 0
    NOUT = NQU = NST = 0
    ER = ER1 = ER2 = ERO = HU = TOUT = YT1 = YT2 = 0.0
    INFO = [0]*315
    IPAR = [0]*301
    IWORK = [0]*345
    DELTA = [0.0]*325
    RPAR = [0.0]*301
    RWORK = [0.0]*850
    Y = [0.0]*325
    YPRIME = [0.0]*325
    _j = 0
    IPASS_[oIPASS] = 1
    NERR = 0
    RTOL_[0] = 0.0
    ATOL_[0] = 0.001
    LRW = 550
    LIW = 45
    NEQ = 2
    NOUT = 10
    if KPRINT >= 2:
        _io.write(LUN, "'1'/1X,' DEMONSTRATION PROGRAM FOR DDASSL',///               1X,' PROBLEM 1..   LINEAR DIFFERENTIAL/ALGEBRAIC SYSTEM..',/      1X,' X1DOT + 10.0*X1 = 0,  X1 + X2 = 1',/                         1X,' X1(0) = 1.0, X2(0) = 0.0',/                                  1X,' NEQ =',I2/                                                   1X,' RTOL =',1P,D10.1,'   ATOL =',D10.1", [NEQ, RTOL_[0], ATOL_[0]])
    for J190 in range(1, 3):
        _p1 = 0
        while True:
            if _p1 == 0:
                for I in range(1, 16):
                    INFO[I-1] = 0
                if J190 == 2:
                    INFO[4] = 1
                if KPRINT > 2:
                    _io.write(LUN, "////1X,' INFO(5) =',I3//                                     6X,'T',15X,'X1',14X,'X2',12X,'NQ',6X,'H',12X/", [INFO[4]])
                T_[0] = 0.0
                Y[0] = 1.0
                Y[1] = 0.0
                YPRIME[0] = -10.0
                YPRIME[1] = 10.0
                TOUT = TOUT1
                ERO = 0.0
                for IOUT in range(1, NOUT + 1):
                    ddassl(ddres1, ([NEQ], 0), (T_, 0), (Y, 0), (YPRIME, 0), ([TOUT], 0), (INFO, 0), (RTOL_, 0), (ATOL_, 0), (IDID_, 0), (RWORK, 0), ([LRW], 0), (IWORK, 0), ([LIW], 0), (RPAR, 0), (IPAR, 0), ddjac1)
                    HU = RWORK[6]
                    NQU = IWORK[7]
                    if KPRINT > 2:
                        _io.write(LUN, '1X,1P,D15.5,D16.5,D16.5,I6,D14.3', [T_[0], Y[0], Y[1], NQU, HU])
                    if IDID_[0] < 0:
                        _p1 = 175
                        _j = 175
                        break
                    YT1 = exp(-(10.0*T_[0]))
                    YT2 = 1.0 - YT1
                    ER1 = abs(YT1 - Y[0])
                    ER2 = abs(YT2 - Y[1])
                    ER = max(ER1, ER2)/ATOL_[0]
                    ERO = max(ERO, ER)
                    if ER > 1000.0:
                        if KPRINT >= 2:
                            _io.write(LUN, "//' WARNING.. ERROR EXCEEDS 1000 * TOLERANCE',                      '  WHEN  T =',1P,D13.5//", [T_[0]])
                        NERR = NERR + 1
                    TOUT = TOUT + DTOUT
                if _j:
                    _j = 0; continue
                _p1 = 175
            if _p1 == 175:
                if IDID_[0] < 0:
                    if KPRINT >= 2:
                        _io.write(LUN, "//'TROUBLE..  DDASSL RETURNED  IDID =',I4,                          '  WHEN  T =',1P,D13.5", [IDID_[0], T_[0]])
                    NERR = NERR + 1
                NST = IWORK[10]
                NFE = IWORK[11]
                NJE = IWORK[12]
                if KPRINT > 2:
                    _io.write(LUN, "//1X,' FINAL STATISTICS FOR THIS RUN..',/                    1X,' NUMBER OF STEPS =',I5/                                       1X,' NUMBER OF F-S   =',I5/                                       1X,' NUMBER OF J-S   =',I5/                                       1X,' ERROR OVERRUN =',1P,D10.2", [NST, NFE, NJE, ERO])
            break
    NEQ = 25
    ML = 5
    MU = 0
    IWORK[0] = ML
    IWORK[1] = MU
    NOUT = 5
    if KPRINT >= 2:
        _io.write(LUN, "'1'/1X,' DEMONSTRATION PROGRAM FOR DDASSL',///               1X,' PROBLEM 2.. YDOT = A * Y , WHERE ',                          ' A IS A BANDED LOWER TRIANGULAR MATRIX',/                        1X,'  DERIVED FROM 2-D ADVECTION PDE',/                           1X,' NEQ =',I3,'   ML =',I2,'   MU =',I2/                         1X,' RTOL =',1P,D10.1,'   ATOL =',D10.1", [NEQ, ML, MU, RTOL_[0], ATOL_[0]])
    for J290 in range(1, 3):
        _p2 = 0
        while True:
            if _p2 == 0:
                for I in range(1, 16):
                    INFO[I-1] = 0
                INFO[5] = 1
                if J290 == 2:
                    INFO[4] = 1
                if KPRINT > 2:
                    _io.write(LUN, "////1X,' INFO(5) =',I3//                                     6X,'T',14X,'MAX.ERR.',5X,'NQ',6X,'H'/", [INFO[4]])
                T_[0] = 0.0
                for I in range(2, NEQ + 1):
                    Y[I-1] = 0.0
                Y[0] = 1.0
                for I in range(1, NEQ + 1):
                    DELTA[I-1] = 0.0
                ddres2((T_, 0), (Y, 0), (DELTA, 0), (YPRIME, 0), ([IRES], 0), (RPAR, 0), (IPAR, 0))
                TOUT = 0.01
                ERO = 0.0
                for IOUT in range(1, NOUT + 1):
                    ddassl(ddres2, ([NEQ], 0), (T_, 0), (Y, 0), (YPRIME, 0), ([TOUT], 0), (INFO, 0), (RTOL_, 0), (ATOL_, 0), (IDID_, 0), (RWORK, 0), ([LRW], 0), (IWORK, 0), ([LIW], 0), (RPAR, 0), (IPAR, 0), ddjac2)
                    dedit2((Y, 0), (T_, 0), (ERM_, 0))
                    HU = RWORK[6]
                    NQU = IWORK[7]
                    if KPRINT > 2:
                        _io.write(LUN, '1X,1P,D15.5,D14.3,I6,D14.3', [T_[0], ERM_[0], NQU, HU])
                    if IDID_[0] < 0:
                        _p2 = 275
                        _j = 275
                        break
                    ER = ERM_[0]/ATOL_[0]
                    ERO = max(ERO, ER)
                    if ER > 1000.0:
                        if KPRINT >= 2:
                            _io.write(LUN, "//' WARNING.. ERROR EXCEEDS 1000 * TOLERANCE',                      '  WHEN  T =',1P,D13.5//", [T_[0]])
                        NERR = NERR + 1
                    TOUT = TOUT*10.0
                if _j:
                    _j = 0; continue
                _p2 = 275
            if _p2 == 275:
                if IDID_[0] < 0:
                    if KPRINT >= 2:
                        _io.write(LUN, "//'TROUBLE..  DDASSL RETURNED  IDID =',I4,                          '  WHEN  T =',1P,D13.5", [IDID_[0], T_[0]])
                    NERR = NERR + 1
                NST = IWORK[10]
                NFE = IWORK[11]
                NJE = IWORK[12]
                if KPRINT > 2:
                    _io.write(LUN, "//1X,' FINAL STATISTICS FOR THIS RUN..',/                    1X,' NUMBER OF STEPS =',I5/                                       1X,' NUMBER OF F-S   =',I5/                                       1X,' NUMBER OF J-S   =',I5/                                       1X,' ERROR OVERRUN =',1P,D10.2", [NST, NFE, NJE, ERO])
            break
    if KPRINT >= 2:
        _io.write(LUN, "////1X,' NUMBER OF ERRORS ENCOUNTERED =',I3", [NERR])
    if NERR > 0:
        IPASS_[oIPASS] = 0
    if IPASS_[oIPASS] == 1 and KPRINT > 1:
        _io.write(LUN, "/,' ----------DDASSL PASSED ALL TESTS----------'", [])
    if IPASS_[oIPASS] == 0 and KPRINT != 0:
        _io.write(LUN, "/,' **********DDASSL FAILED SOME TESTS*********'", [])
    return
