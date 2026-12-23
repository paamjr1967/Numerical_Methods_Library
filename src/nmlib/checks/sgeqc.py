from .._rt import _io, _pow
from ..routines.r1mach import r1mach
from ..routines.sgefs import sgefs
from ..routines.sgeir import sgeir

A = [5.0, 1.0, 0.3, 2.1, 0.0, -1.0, -0.5, 1.0, 1.0, 0.0, 4.5, -1.0, -1.7, 2.0, 0.0, 0.5, 2.0, 0.6, 1.3, 0.0]
B = [0.0, 3.5, 3.6, 2.4]
BXEX = [1.0, 1.0, -1.0, 1.0]
LIST = ['GEFS', 'GEIR']

def sgeqc(_LUN, _KPRINT, _NERR):
    """Quick check for SGEFS and SGEIR."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    NERR_, oNERR = _NERR
    IND_ = [0]
    ERRCMP = ERRMAX = 0.0
    I = ITASK = J = KPROG = LDA = N = 0
    ATEMP = [0.0]*320
    BTEMP = [0.0]*304
    WORK = [0.0]*320
    IWORK = [0]*304
    N = 4
    LDA = 5
    NERR_[oNERR] = 0
    ERRCMP = _pow(r1mach(([4], 0)), 0.8)
    if KPRINT >= 2:
        _io.write(LUN, "//, 2X, 'SGEFS and SGEIR Quick Check' /", [])
    for KPROG in range(1, 3):
        ITASK = 1
        for I in range(1, N + 1):
            BTEMP[I-1] = B[I-1]
        for J in range(1, N + 1):
            for I in range(1, N + 1):
                ATEMP[I+J*5-6] = A[I+J*5-6]
        if KPROG == 1:
            sgefs((ATEMP, 0), ([LDA], 0), ([N], 0), (BTEMP, 0), ([ITASK], 0), (IND_, 0), (WORK, 0), (IWORK, 0))
        else:
            sgeir((ATEMP, 0), ([LDA], 0), ([N], 0), (BTEMP, 0), ([ITASK], 0), (IND_, 0), (WORK, 0), (IWORK, 0))
        if IND_[0] < 0:
            if KPRINT >= 2:
                _io.write(LUN, "/, 5X, 'S', A, ' Normal test PASSED'", [LIST[KPROG-1], IND_[0]])
            NERR_[oNERR] = NERR_[oNERR] + 1
        ERRMAX = 0.0
        for I in range(1, N + 1):
            ERRMAX = max(ERRMAX, abs(BTEMP[I-1] - BXEX[I-1]))
        if ERRCMP > ERRMAX:
            if KPRINT >= 3:
                _io.write(LUN, "/, 5X, 'S', A, ' Normal test PASSED'", [LIST[KPROG-1]])
        else:
            if KPRINT >= 2:
                _io.write(LUN, "/, 5X, 'S', A, ' Test FAILED, MAX ABS(ERROR) is', E13.5", [LIST[KPROG-1], ERRMAX])
            NERR_[oNERR] = NERR_[oNERR] + 1
        ITASK = 1
        for I in range(1, N + 1):
            BTEMP[I-1] = B[I-1]
        for J in range(1, N + 1):
            for I in range(1, N + 1):
                ATEMP[I+J*5-6] = A[I+J*5-6]
        for J in range(1, N + 1):
            ATEMP[J*5-5] = 0.0
        if KPROG == 1:
            sgefs((ATEMP, 0), ([LDA], 0), ([N], 0), (BTEMP, 0), ([ITASK], 0), (IND_, 0), (WORK, 0), (IWORK, 0))
        else:
            sgeir((ATEMP, 0), ([LDA], 0), ([N], 0), (BTEMP, 0), ([ITASK], 0), (IND_, 0), (WORK, 0), (IWORK, 0))
        if IND_[0] == -4:
            if KPRINT >= 3:
                _io.write(LUN, "/, 5X, 'S', A, ' Singular test PASSED'", [LIST[KPROG-1]])
        else:
            if KPRINT >= 2:
                _io.write(LUN, "/, 5X, 'S', A, ' Singular test FAILED, IND=', I3", [LIST[KPROG-1], IND_[0]])
            NERR_[oNERR] = NERR_[oNERR] + 1
    if KPRINT >= 3 and NERR_[oNERR] == 0:
        _io.write(LUN, "/, 2X, 'SGEFS and SGEIR Quick Check PASSED' /", [])
    if KPRINT >= 2 and NERR_[oNERR] != 0:
        _io.write(LUN, "/, 2X, 'SGEFS and SGEIR Quick Check FAILED' /", [])
    return
