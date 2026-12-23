from .._rt import _io
from ..routines.cgeco import cgeco
from ..routines.cgedi import cgedi
from ..routines.cgefa import cgefa
from ..routines.cgesl import cgesl

RCND = 0.24099
KPROG = 'GEFA GECO GESL GEDI'
KFAIL = 'INFO RCOND SOLUTION DETERMINANT INVERSE'
A = [complex(2.0, 0.0), complex(0.0, 1.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, -1.0), 
    complex(2.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(3.0, 0.0), complex(0.0, 1.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, -1.0), 
    complex(4.0, 0.0)]
B = [complex(3.0, 2.0), complex(-1.0, 3.0), complex(0.0, -4.0), complex(5.0, 0.0)]
C = [complex(1.0, 1.0), complex(0.0, 1.0), complex(0.0, -1.0), complex(1.0, 0.0)]
AINV = [complex(0.66667, 0.0), complex(0.0, -0.33333), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.33333), complex(0.66667, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.36364, 0.0), complex(0.0, -0.09091), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.09091), complex(0.27273, 0.0)]
DC = [complex(3.3, 0.0), complex(1.0, 0.0)]

def cgeck(_LUN, _KPRINT, _NERR):
    """Quick check for CGEFA, CGECO, CGESL and CGEDI."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    NERR_, oNERR = _NERR
    RCOND_ = [0.0]
    INFO_ = [0]
    XA = XB = complex(0.0, 0.0)
    R = 0.0
    LDA = N = I = J = INDX = 0
    AT = [complex(0.0, 0.0)]*320
    BT = [complex(0.0, 0.0)]*304
    DET = [complex(0.0, 0.0)]*302
    Z = [complex(0.0, 0.0)]*304
    IPVT = [0]*304
    def DELX(XA_f, XB_f): return abs((XA_f - XB_f).real) + abs((XA_f - XB_f).imag)
    LDA = 5
    N = 4
    NERR_[oNERR] = 0
    for J in range(1, N + 1):
        BT[J-1] = B[J-1]
        for I in range(1, N + 1):
            AT[I+J*5-6] = A[I+J*4-5]
    cgefa((AT, 0), ([LDA], 0), ([N], 0), (IPVT, 0), (INFO_, 0))
    if INFO_[0] != 0:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[:4], KFAIL[:4]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    cgesl((AT, 0), ([LDA], 0), ([N], 0), (IPVT, 0), (BT, 0), ([0], 0))
    INDX = 0
    for I in range(1, N + 1):
        if DELX(C[I-1], BT[I-1]) > 0.0001:
            INDX = INDX + 1
    if INDX != 0:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[10:14], KFAIL[11:19]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    for J in range(1, N + 1):
        BT[J-1] = B[J-1]
        for I in range(1, N + 1):
            AT[I+J*5-6] = A[I+J*4-5]
    cgeco((AT, 0), ([LDA], 0), ([N], 0), (IPVT, 0), (RCOND_, 0), (Z, 0))
    R = abs(RCND - RCOND_[0])
    if R >= 0.0001:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[5:9], KFAIL[5:10]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    cgesl((AT, 0), ([LDA], 0), ([N], 0), (IPVT, 0), (BT, 0), ([1], 0))
    INDX = 0
    for I in range(1, N + 1):
        if DELX(C[I-1], BT[I-1]) > 0.0001:
            INDX = INDX + 1
    if INDX != 0:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[10:14], KFAIL[11:19]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    cgedi((AT, 0), ([LDA], 0), ([N], 0), (IPVT, 0), (DET, 0), (Z, 0), ([11], 0))
    INDX = 0
    for I in range(1, 3):
        if DELX(DC[I-1], DET[I-1]) > 0.0001:
            INDX = INDX + 1
    if INDX != 0:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[15:19], KFAIL[20:31]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    INDX = 0
    for I in range(1, N + 1):
        for J in range(1, N + 1):
            if DELX(AINV[I+J*4-5], AT[I+J*5-6]) > 0.0001:
                INDX = INDX + 1
    if INDX != 0:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[15:19], KFAIL[32:39]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    if KPRINT >= 2 or NERR_[oNERR] != 0:
        _io.write(LUN, "/' * CGECK - TEST FOR CGEFA, CGECO, CGESL AND CGEDI FOUND '   , I1, ' ERRORS.'/", [NERR_[oNERR]])
    return
