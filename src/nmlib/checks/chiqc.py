from .._rt import _io
from ..routines.chico import chico
from ..routines.chidi import chidi
from ..routines.chifa import chifa
from ..routines.chisl import chisl

RCND = 0.24099
KPROG = 'HIFA HICO HISL HIDI'
KFAIL = 'INFO RCOND SOLUTION DETERMINANT INVERSE INERTIA'
A = [complex(2.0, 0.0), complex(0.0, 1.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, -1.0), 
    complex(2.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(3.0, 0.0), complex(0.0, 1.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, -1.0), 
    complex(4.0, 0.0)]
B = [complex(3.0, 2.0), complex(-1.0, 3.0), complex(0.0, -4.0), complex(5.0, 0.0)]
C = [complex(1.0, 1.0), complex(0.0, 1.0), complex(0.0, -1.0), complex(1.0, 0.0)]
AINV = [complex(0.66667, 0.0), complex(0.0, 1.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.33333), 
    complex(0.66667, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.36364, 0.0), complex(0.0, 1.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.09091), 
    complex(0.27273, 0.0)]
DC = [3.3, 1.0]
IRT = [4, 0, 0]

def chiqc(_LUN, _KPRINT, _NERR):
    """Quick check for CHIFA, CHICO, CHISL and CHIDI."""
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
    Z = [complex(0.0, 0.0)]*304
    DET = [0.0]*302
    IPVT = [0]*304
    INERT = [0]*303
    def DELX(XA_f, XB_f): return abs((XA_f - XB_f).real) + abs((XA_f - XB_f).imag)
    LDA = 5
    N = 4
    NERR_[oNERR] = 0
    for J in range(1, N + 1):
        BT[J-1] = B[J-1]
        for I in range(1, N + 1):
            AT[I+J*5-6] = A[I+J*4-5]
    chifa((AT, 0), ([LDA], 0), ([N], 0), (IPVT, 0), (INFO_, 0))
    if INFO_[0] != 0:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[:4], KFAIL[:4]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    chisl((AT, 0), ([LDA], 0), ([N], 0), (IPVT, 0), (BT, 0))
    INDX = 0
    for I in range(1, N + 1):
        if DELX(C[I-1], BT[I-1]) > 0.0001:
            INDX = INDX + 1
    if INDX != 0:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[10:14], KFAIL[11:19]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    for J in range(1, N + 1):
        for I in range(1, N + 1):
            AT[I+J*5-6] = A[I+J*4-5]
    chico((AT, 0), ([LDA], 0), ([N], 0), (IPVT, 0), (RCOND_, 0), (Z, 0))
    R = abs(RCND - RCOND_[0])
    if R >= 0.0001:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[5:9], KFAIL[5:10]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    chidi((AT, 0), ([LDA], 0), ([N], 0), (IPVT, 0), (DET, 0), (INERT, 0), (Z, 0), ([111], 0))
    INDX = 0
    for I in range(1, 3):
        if abs(DC[I-1] - DET[I-1]) > 0.0001:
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
    INDX = 0
    for I in range(1, 4):
        if INERT[I-1] - IRT[I-1] != 0:
            INDX = INDX + 1
    if INDX != 0:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[15:19], KFAIL[40:47]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    if KPRINT >= 2 or NERR_[oNERR] != 0:
        _io.write(LUN, "/' * CHIQC - TEST FOR CHIFA, CHICO, CHISL AND CHIDI FOUND '   , I1, ' ERRORS.'/", [NERR_[oNERR]])
    return
