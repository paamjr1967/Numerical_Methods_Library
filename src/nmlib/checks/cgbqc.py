from .._rt import _io
from ..routines.cgbco import cgbco
from ..routines.cgbdi import cgbdi
from ..routines.cgbfa import cgbfa
from ..routines.cgbsl import cgbsl

RCND = 0.24099
KFAIL = 'INFO RCOND SOLUTION DETERMINANT INVERSE'
KPROG = 'GBFA GBCO GBSL GBDI'
ABD = [complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(2.0, 0.0), 
    complex(0.0, 1.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, -1.0), 
    complex(2.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(3.0, 0.0), complex(0.0, 1.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, -1.0), complex(4.0, 0.0), complex(0.0, 0.0)]
B = [complex(3.0, 2.0), complex(-1.0, 3.0), complex(0.0, -4.0), complex(5.0, 0.0)]
C = [complex(1.0, 1.0), complex(0.0, 1.0), complex(0.0, -1.0), complex(1.0, 0.0)]
DC = [complex(3.3, 0.0), complex(1.0, 0.0)]

def cgbqc(_LUN, _KPRINT, _NERR):
    """Quick check for CGBFA, CGBCO, CGBSL and CGBDI."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    NERR_, oNERR = _NERR
    RCOND_ = [0.0]
    INFO_ = [0]
    XA = XB = complex(0.0, 0.0)
    R = 0.0
    LDA = N = I = J = INDX = ML = MU = 0
    AT = [complex(0.0, 0.0)]*328
    BT = [complex(0.0, 0.0)]*304
    DET = [complex(0.0, 0.0)]*302
    Z = [complex(0.0, 0.0)]*304
    IPVT = [0]*304
    def DELX(XA_f, XB_f): return abs((XA_f - XB_f).real) + abs((XA_f - XB_f).imag)
    LDA = 7
    N = 4
    ML = 1
    MU = 3
    NERR_[oNERR] = 0
    for J in range(1, N + 1):
        BT[J-1] = B[J-1]
        for I in range(1, 7):
            AT[I+J*7-8] = ABD[I+J*6-7]
    cgbfa((AT, 0), ([LDA], 0), ([N], 0), ([ML], 0), ([MU], 0), (IPVT, 0), (INFO_, 0))
    if INFO_[0] != 0:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[:4], KFAIL[:4]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    cgbsl((AT, 0), ([LDA], 0), ([N], 0), ([ML], 0), ([MU], 0), (IPVT, 0), (BT, 0), ([0], 0))
    INDX = 0
    for I in range(1, N + 1):
        if DELX(C[I-1], BT[I-1]) > 0.0001:
            INDX = INDX + 1
    if INDX != 0:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[10:14], KFAIL[11:19]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    for J in range(1, N + 1):
        BT[J-1] = B[J-1]
        for I in range(1, 7):
            AT[I+J*7-8] = ABD[I+J*6-7]
    cgbco((AT, 0), ([LDA], 0), ([N], 0), ([ML], 0), ([MU], 0), (IPVT, 0), (RCOND_, 0), (Z, 0))
    R = abs(RCND - RCOND_[0])
    if R >= 0.0001:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[5:9], KFAIL[5:10]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    cgbsl((AT, 0), ([LDA], 0), ([N], 0), ([ML], 0), ([MU], 0), (IPVT, 0), (BT, 0), ([1], 0))
    INDX = 0
    for I in range(1, N + 1):
        if DELX(C[I-1], BT[I-1]) > 0.0001:
            INDX = INDX + 1
    if INDX != 0:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[10:14], KFAIL[11:19]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    cgbdi((AT, 0), ([LDA], 0), ([N], 0), ([ML], 0), ([MU], 0), (IPVT, 0), (DET, 0))
    INDX = 0
    for I in range(1, 3):
        if DELX(DC[I-1], DET[I-1]) > 0.0001:
            INDX = INDX + 1
    if INDX != 0:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[15:19], KFAIL[20:31]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    if KPRINT >= 2 or NERR_[oNERR] != 0:
        _io.write(LUN, "/' * CGBQC - TEST FOR CGBFA, CGBCO, CGBSL AND CGBDI FOUND '   , I1, ' ERRORS.'/", [NERR_[oNERR]])
    return
