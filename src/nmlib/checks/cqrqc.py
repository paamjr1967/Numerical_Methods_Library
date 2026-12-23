from .._rt import _io
from ..routines.cqrdc import cqrdc
from ..routines.cqrsl import cqrsl

KPROG = 'QRDC QRSL'
KFAIL = 'FACTOR QRAUX  JPVT  QY        QTY       SOLUTION  RSD        XB        INFO'
A = [complex(2.0, 0.0), complex(0.0, 1.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, -1.0), 
    complex(2.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(3.0, 0.0), complex(0.0, 1.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, -1.0), 
    complex(4.0, 0.0)]
Y = [complex(3.0, 2.0), complex(-1.0, 3.0), complex(0.0, -4.0), complex(5.0, 0.0)]
AC = [complex(-3.16228, 0.0), complex(0.0, 0.0), complex(0.94868, 0.0), complex(0.0, 0.31623), 
    complex(0.0, 2.21359), complex(-3.47851, 0.0), complex(0.0, 0.31623), complex(0.94868, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(2.23607, 0.0), complex(0.0, 0.70711), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, -1.78885), complex(-1.34164, 0.0)]
QRAUXC = [complex(1.0, 0.0), complex(1.0, 0.0), complex(1.70711, 0.0), complex(0.0, 0.0)]
QYC = [complex(0.0, -5.81378), complex(-2.68328, 0.0), complex(-1.89737, -1.58114), complex(1.58114, -3.79473)]
QTYC = [complex(0.0, 5.37587), complex(-3.47851, 0.0), complex(4.02492, 2.23607), complex(0.0, -1.34164)]
BC = [complex(0.0, -1.0), complex(1.0, 0.0), complex(1.0, 1.0), complex(0.0, 1.0)]
RSDC = [complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0)]
XBC = [complex(3.0, 2.0), complex(-1.0, 3.0), complex(0.0, -4.0), complex(5.0, 0.0)]
JPVT = [0, -1, 1, 0]
JPVTC = [3, 4, 1, 2]

def cqrqc(_LUN, _KPRINT, _NERR):
    """Quick check for CQRDC and CQRSL."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    NERR_, oNERR = _NERR
    INFO_ = [0]
    X1 = X2 = complex(0.0, 0.0)
    LDX = N = P = JOB = K = I = J = L = 0
    QRAUX = [complex(0.0, 0.0)]*304
    WORK = [complex(0.0, 0.0)]*304
    QY = [complex(0.0, 0.0)]*304
    QTY = [complex(0.0, 0.0)]*304
    B = [complex(0.0, 0.0)]*304
    RSD = [complex(0.0, 0.0)]*304
    XB = [complex(0.0, 0.0)]*304
    AT = [complex(0.0, 0.0)]*320
    JPVTT = [0]*304
    INDX = [0]*305
    def DELX(X1_f, X2_f): return abs((X1_f - X2_f).real) + abs((X1_f - X2_f).imag)
    LDX = 5
    N = 4
    P = 4
    K = 4
    NERR_[oNERR] = 0
    for J in range(1, N + 1):
        JPVTT[J-1] = JPVT[J-1]
        for I in range(1, N + 1):
            AT[I+J*5-6] = A[I+J*4-5]
    JOB = 1
    cqrdc((AT, 0), ([LDX], 0), ([N], 0), ([P], 0), (QRAUX, 0), (JPVTT, 0), (WORK, 0), ([JOB], 0))
    INDX[0] = 0
    for J in range(1, N + 1):
        for I in range(1, N + 1):
            if DELX(AT[I+J*5-6], AC[I+J*4-5]) > 0.0001:
                INDX[0] = INDX[0] + 1
    if INDX[0] != 0:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[:4], KFAIL[:6]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    for I in range(1, 3):
        INDX[I-1] = 0
    for I in range(1, N + 1):
        if DELX(QRAUX[I-1], QRAUXC[I-1]) > 0.0001:
            INDX[0] = INDX[0] + 1
        if JPVTT[I-1] != JPVTC[I-1]:
            INDX[1] = INDX[1] + 1
    for I in range(1, 3):
        L = 7*I + 1
        if INDX[I-1] != 0:
            _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[:4], KFAIL[L - 1:L + 4]])
            NERR_[oNERR] = NERR_[oNERR] + 1
    JOB = 11111
    for I in range(1, 6):
        INDX[I-1] = 0
    cqrsl((AT, 0), ([LDX], 0), ([N], 0), ([K], 0), (QRAUX, 0), (Y, 0), (QY, 0), (QTY, 0), (B, 0), (RSD, 0), (XB, 0), ([JOB], 0), (INFO_, 0))
    for I in range(1, N + 1):
        if DELX(QY[I-1], QYC[I-1]) > 0.0001:
            INDX[0] = INDX[0] + 1
        if DELX(QTY[I-1], QTYC[I-1]) > 0.0001:
            INDX[1] = INDX[1] + 1
        if DELX(B[I-1], BC[I-1]) > 0.0001:
            INDX[2] = INDX[2] + 1
        if DELX(RSD[I-1], RSDC[I-1]) > 0.0001:
            INDX[3] = INDX[3] + 1
        if DELX(XB[I-1], XBC[I-1]) > 0.0001:
            INDX[4] = INDX[4] + 1
    for I in range(1, 6):
        L = 10*I + 11
        if INDX[I-1] != 0:
            _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[5:9], KFAIL[L - 1:L + 8]])
            NERR_[oNERR] = NERR_[oNERR] + 1
    if INFO_[0] != 0:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[5:9], KFAIL[70:74]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    if KPRINT >= 2 or NERR_[oNERR] != 0:
        _io.write(LUN, "/' * CQRQC - TEST FOR CQRDC AND CQRSL FOUND ', I1,            ' ERRORS.'/", [NERR_[oNERR]])
    return
