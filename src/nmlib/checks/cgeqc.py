from .._rt import _io
from ..routines.cgefs import cgefs
from ..routines.cgeir import cgeir

A = [complex(2.0, 3.0), complex(1.0, 1.0), complex(1.0, 2.0), complex(2.0, 0.0), complex(1.0, -1.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(2.0, 5.0), complex(3.0, 2.0)]
B = [complex(-1.0, 1.0), complex(-5.0, 4.0), complex(-4.0, 7.0)]
BXEX = [complex(0.021459, 2.09012), complex(2.61373, -1.62231), complex(0.785407, 1.09871)]
LIST = ['GEFS', 'GEIR']

def cgeqc(_LUN, _KPRINT, _NERR):
    """Quick check for CGEFS and CGEIR."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    NERR_, oNERR = _NERR
    IND_ = [0]
    XA = XB = complex(0.0, 0.0)
    I = INDX = ITASK = J = KPROG = LDA = N = 0
    ATEMP = [complex(0.0, 0.0)]*315
    BTEMP = [complex(0.0, 0.0)]*303
    WORK = [complex(0.0, 0.0)]*312
    IWORK = [0]*303
    def DELX(XA_f, XB_f): return abs((XA_f - XB_f).real) + abs((XA_f - XB_f).imag)
    N = 3
    LDA = 5
    NERR_[oNERR] = 0
    if KPRINT >= 2:
        _io.write(LUN, "//, 2X, 'CGEFS and CGEIR Quick Check' /", [])
    for KPROG in range(1, 3):
        ITASK = 1
        for I in range(1, N + 1):
            BTEMP[I-1] = B[I-1]
        for J in range(1, N + 1):
            for I in range(1, N + 1):
                ATEMP[I+J*5-6] = A[I+J*3-4]
        if KPROG == 1:
            cgefs((ATEMP, 0), ([LDA], 0), ([N], 0), (BTEMP, 0), ([ITASK], 0), (IND_, 0), (WORK, 0), (IWORK, 0))
        else:
            cgeir((ATEMP, 0), ([LDA], 0), ([N], 0), (BTEMP, 0), ([ITASK], 0), (IND_, 0), (WORK, 0), (IWORK, 0))
        if IND_[0] < 0:
            if KPRINT >= 2:
                _io.write(LUN, "/, 5X, 'C', A, ' Test FAILED'", [LIST[KPROG-1], IND_[0]])
            NERR_[oNERR] = NERR_[oNERR] + 1
        INDX = 0
        for I in range(1, N + 1):
            if DELX(BXEX[I-1], BTEMP[I-1]) > 0.0001:
                INDX = INDX + 1
        if INDX == 0:
            if KPRINT >= 3:
                _io.write(LUN, "/, 5X, 'C', A, ' Normal test PASSED'", [LIST[KPROG-1]])
        else:
            if KPRINT >= 2:
                _io.write(LUN, "/, 5X, 'C', A, ' Test FAILED'", [LIST[KPROG-1]])
            NERR_[oNERR] = NERR_[oNERR] + 1
        ITASK = 1
        for I in range(1, N + 1):
            BTEMP[I-1] = B[I-1]
        for J in range(1, N + 1):
            for I in range(1, N + 1):
                ATEMP[I+J*5-6] = A[I+J*3-4]
        for J in range(1, N + 1):
            ATEMP[J*5-5] = complex(0.0, 0.0)
        if KPROG == 1:
            cgefs((ATEMP, 0), ([LDA], 0), ([N], 0), (BTEMP, 0), ([ITASK], 0), (IND_, 0), (WORK, 0), (IWORK, 0))
        else:
            cgeir((ATEMP, 0), ([LDA], 0), ([N], 0), (BTEMP, 0), ([ITASK], 0), (IND_, 0), (WORK, 0), (IWORK, 0))
        if IND_[0] == -4:
            if KPRINT >= 3:
                _io.write(LUN, "/, 5X, 'C', A, ' Singular test PASSED'", [LIST[KPROG-1]])
        else:
            if KPRINT >= 2:
                _io.write(LUN, "/, 5X, 'C', A, ' Singular test FAILED, IND=', I3", [LIST[KPROG-1], IND_[0]])
            NERR_[oNERR] = NERR_[oNERR] + 1
    if KPRINT >= 3 and NERR_[oNERR] == 0:
        _io.write(LUN, "/, 2X, 'CGEFS and CGEIR Quick Check PASSED' /", [])
    if KPRINT >= 2 and NERR_[oNERR] != 0:
        _io.write(LUN, "/, 2X, 'CGEFS and CGEIR Quick Check FAILED' /", [])
    return
