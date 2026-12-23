from .._rt import _io
from ..routines.dpchcm import dpchcm

ISMEX1 = [1, 1, -1, 1, 1, -1, 1, 1, -1, 1, 1, -1, 1, 1, -1, 2]
ISMEX2 = [1, 2, 2, 1, 2, 2, 1, 2]
ISMEX3 = [1]*6
ISMEXB = [1, 3, 1, -1, -3, -1, 2]
NS = [16, 8, 6]

def dpchq4(_LUN, _KPRINT, _IPASS):
    """Test the PCHIP monotonicity checker DPCHCM."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IERR_ = [0]
    SKIP_ = [False]
    I = IFAIL = INCFD = K = N = 0
    ISMON = [0]*316
    D = [0.0]*316
    DB = [0.0]*307
    F = [0.0]*316
    FB = [0.0]*307
    X = [0.0]*316
    _j = 0
    if KPRINT >= 3:
        _io.write(LUN, "'1'//10X,'TEST DPCHIP MONOTONICITY CHECKER'", [])
    if KPRINT >= 2:
        _io.write(LUN, "//10X,'DPCHQ4 RESULTS'/10X,'--------------'", [])
    for I in range(1, 17):
        X[I-1] = float(I)
        D[I-1] = 0.0
    for I in range(2, 17, 3):
        D[I-1] = 2.0
    for I in range(1, 4):
        F[I-1] = X[I-1]
        F[I+2] = F[I-1] + 1.0
        F[I+5] = F[I+2] + 1.0
        F[I+8] = F[I+5] + 1.0
        F[I+11] = F[I+8] + 1.0
    F[15] = 6.0
    FB[0] = 0.0
    FB[1] = 2.0
    FB[2] = 3.0
    FB[3] = 5.0
    DB[0] = 1.0
    DB[1] = 3.0
    DB[2] = 3.0
    DB[3] = 0.0
    for I in range(1, 4):
        FB[7 - I] = FB[I-1]
        DB[7 - I] = -DB[I-1]
    IFAIL = 0
    if KPRINT >= 3:
        _io.write(LUN, "// 5X,'DATA:'                                                     // 9X,'I',4X,'X',5X,'F',5X,'D',5X,'FB',4X,'DB'", [])
        for I in range(1, 8):
            _io.write(LUN, '5X,I5,5F6.1', [I, X[I-1], F[I-1], D[I-1], FB[I-1], DB[I-1]])
        for I in range(7 + 1, 17):
            _io.write(LUN, '5X,I5,5F6.1', [I, X[I-1], F[I-1], D[I-1]])
    while True:
        _p1 = 0
        while True:
            if _p1 == 0:
                for INCFD in range(1, 4):
                    N = NS[INCFD-1]
                    SKIP_[0] = False
                    dpchcm(([N], 0), (X, 0), (F, 0), (D, 0), ([INCFD], 0), (SKIP_, 0), (ISMON, 0), (IERR_, 0))
                    if KPRINT >= 3:
                        _io.write(LUN, "/4X,'INCFD =',I2,':  IERR =',I3/15X,'ISMON =',16I3", [INCFD, IERR_[0], *[_x for I_i in range(1, N + 1) for _x in [ISMON[I_i-1]]]])
                    if IERR_[0] != 0:
                        IFAIL = IFAIL + 1
                        if KPRINT >= 3:
                            _io.write(LUN, "' *** Failed -- bad IERR value.'", [])
                    else:
                        for I in range(1, N + 1):
                            if INCFD == 1:
                                if ISMON[I-1] != ISMEX1[I-1]:
                                    IFAIL = IFAIL + 1
                                    if KPRINT >= 3:
                                        _io.write(LUN, "' *** Failed -- expect:',16I3", [*[_x for K_i in range(1, N + 1) for _x in [ISMEX1[K_i-1]]]])
                                    _j = 30
                                    break
                            elif INCFD == 2:
                                if ISMON[I-1] != ISMEX2[I-1]:
                                    IFAIL = IFAIL + 1
                                    if KPRINT >= 3:
                                        _io.write(LUN, "' *** Failed -- expect:',16I3", [*[_x for K_i in range(1, N + 1) for _x in [ISMEX2[K_i-1]]]])
                                    _j = 30
                                    break
                            else:
                                if ISMON[I-1] != ISMEX3[I-1]:
                                    IFAIL = IFAIL + 1
                                    if KPRINT >= 3:
                                        _io.write(LUN, "' *** Failed -- expect:',16I3", [*[_x for K_i in range(1, N + 1) for _x in [ISMEX3[K_i-1]]]])
                                    _j = 30
                                    break
                        if _j:
                            _j = 0; continue
                SKIP_[0] = False
                dpchcm(([7], 0), (X, 0), (FB, 0), (DB, 0), ([1], 0), (SKIP_, 0), (ISMON, 0), (IERR_, 0))
                if KPRINT >= 3:
                    _io.write(LUN, "/4X,' Bug test:  IERR =',I3/15X,'ISMON =',7I3", [IERR_[0], *[_x for I_i in range(1, 7 + 1) for _x in [ISMON[I_i-1]]]])
                if IERR_[0] != 0:
                    IFAIL = IFAIL + 1
                    if KPRINT >= 3:
                        _io.write(LUN, "' *** Failed -- bad IERR value.'", [])
                else:
                    for I in range(1, 8):
                        if ISMON[I-1] != ISMEXB[I-1]:
                            IFAIL = IFAIL + 1
                            if KPRINT >= 3:
                                _io.write(LUN, "' *** Failed -- expect:',16I3", [*[_x for K_i in range(1, 7 + 1) for _x in [ISMEXB[K_i-1]]]])
                            _p1 = 35
                            _j = 35
                            break
                    if _j:
                        _j = 0; continue
                _p1 = 35
            if _p1 == 35:
                if F[0] < 0.0:
                    if KPRINT >= 2 and IFAIL != 0:
                        _io.write(LUN, "/' *** TROUBLE ***',I5,' MONOTONICITY TESTS FAILED.'", [IFAIL])
                    if IFAIL == 0:
                        IPASS_[oIPASS] = 1
                        if KPRINT >= 2:
                            _io.write(LUN, "/' ------------ DPCHIP PASSED  ALL MONOTONICITY TESTS',           ' ------------'", [])
                    else:
                        IPASS_[oIPASS] = 0
                        if KPRINT >= 1:
                            _io.write(LUN, "/' ************ DPCHIP FAILED SOME MONOTONICITY TESTS',           ' ************'", [])
                    return
                if KPRINT >= 3:
                    _io.write(LUN, "/4X,'Changing sign of data.....'", [])
                for I in range(1, 17):
                    F[I-1] = -F[I-1]
                    D[I-1] = -D[I-1]
                    if ISMEX1[I-1] != 2:
                        ISMEX1[I-1] = -ISMEX1[I-1]
                for I in range(1, 9):
                    if ISMEX2[I-1] != 2:
                        ISMEX2[I-1] = -ISMEX2[I-1]
                for I in range(1, 7):
                    if ISMEX3[I-1] != 2:
                        ISMEX3[I-1] = -ISMEX3[I-1]
                for I in range(1, 8):
                    FB[I-1] = -FB[I-1]
                    DB[I-1] = -DB[I-1]
                    if ISMEXB[I-1] != 2:
                        ISMEXB[I-1] = -ISMEXB[I-1]
                _j = 25
                break
            break
        if _j:
            _j = 0; continue
        break
