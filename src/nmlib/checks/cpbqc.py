from .._rt import _io
from ..routines.cpbco import cpbco
from ..routines.cpbdi import cpbdi
from ..routines.cpbfa import cpbfa
from ..routines.cpbsl import cpbsl

RCND = 0.24099
KPROG = 'PBFA PBCO PBSL PBDI'
KFAIL = 'INFO RCOND SOLUTION DETERMINANT INVERSE'
ABD = [complex(0.0, 0.0), complex(2.0, 0.0), complex(0.0, -1.0), complex(2.0, 0.0), complex(0.0, 0.0), 
    complex(3.0, 0.0), complex(0.0, -1.0), complex(4.0, 0.0)]
B = [complex(3.0, 2.0), complex(-1.0, 3.0), complex(0.0, -4.0), complex(5.0, 0.0)]
C = [complex(1.0, 1.0), complex(0.0, 1.0), complex(0.0, -1.0), complex(1.0, 0.0)]
DC = [3.3, 1.0]

def cpbqc(_LUN, _KPRINT, _NERR):
    """Quick check for CPBFA, CPBCO, CPBSL and CPBDI."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    NERR_, oNERR = _NERR
    RCOND_ = [0.0]
    INFO_ = [0]
    XA = XB = complex(0.0, 0.0)
    R = 0.0
    LDA = N = I = J = INDX = M = 0
    AT = [complex(0.0, 0.0)]*312
    BT = [complex(0.0, 0.0)]*304
    Z = [complex(0.0, 0.0)]*304
    DET = [0.0]*302
    def DELX(XA_f, XB_f): return abs((XA_f - XB_f).real) + abs((XA_f - XB_f).imag)
    LDA = 3
    N = 4
    M = 1
    NERR_[oNERR] = 0
    for J in range(1, N + 1):
        BT[J-1] = B[J-1]
        for I in range(1, 3):
            AT[I+J*3-4] = ABD[I+J*2-3]
    cpbfa((AT, 0), ([LDA], 0), ([N], 0), ([M], 0), (INFO_, 0))
    if INFO_[0] != 0:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[:4], KFAIL[:4]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    cpbsl((AT, 0), ([LDA], 0), ([N], 0), ([M], 0), (BT, 0))
    INDX = 0
    for I in range(1, N + 1):
        if DELX(C[I-1], BT[I-1]) > 0.0001:
            INDX = INDX + 1
    if INDX != 0:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[10:14], KFAIL[11:19]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    for J in range(1, N + 1):
        for I in range(1, 3):
            AT[I+J*3-4] = ABD[I+J*2-3]
    cpbco((AT, 0), ([LDA], 0), ([N], 0), ([M], 0), (RCOND_, 0), (Z, 0), (INFO_, 0))
    R = abs(RCND - RCOND_[0])
    if R >= 0.0001:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[5:9], KFAIL[5:10]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    if INFO_[0] != 0:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[5:9], KFAIL[:4]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    cpbdi((AT, 0), ([LDA], 0), ([N], 0), ([M], 0), (DET, 0))
    INDX = 0
    for I in range(1, 3):
        if abs(DC[I-1] - DET[I-1]) > 0.0001:
            INDX = INDX + 1
    if INDX != 0:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[15:19], KFAIL[20:31]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    if KPRINT >= 2 or NERR_[oNERR] != 0:
        _io.write(LUN, "/' * CPBQC - TEST FOR CPBFA, CPBCO, CPBSL AND CPBDI FOUND '   , I1, ' ERRORS.'/", [NERR_[oNERR]])
    return
