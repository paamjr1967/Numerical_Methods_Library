from .._rt import _io
from ..routines.cppco import cppco
from ..routines.cppdi import cppdi
from ..routines.cppfa import cppfa
from ..routines.cppsl import cppsl

RCND = 0.24099
KPROG = 'PPFA PPCO PPSL PPDI'
KFAIL = 'INFO RCOND SOLUTION DETERMINANT INVERSE'
AP = [complex(2.0, 0.0), complex(0.0, -1.0), complex(2.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(3.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, -1.0), complex(4.0, 0.0)]
B = [complex(3.0, 2.0), complex(-1.0, 3.0), complex(0.0, -4.0), complex(5.0, 0.0)]
C = [complex(1.0, 1.0), complex(0.0, 1.0), complex(0.0, -1.0), complex(1.0, 0.0)]
AINV = [complex(0.66667, 0.0), complex(0.0, 0.33333), complex(0.66667, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.36364, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.09091), 
    complex(0.27273, 0.0)]
DC = [3.3, 1.0]

def cppqc(_LUN, _KPRINT, _NERR):
    """Quick check for CPPFA, CPPCO, CPPSL and CPPDI."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    NERR_, oNERR = _NERR
    RCOND_ = [0.0]
    INFO_ = [0]
    XA = XB = complex(0.0, 0.0)
    R = 0.0
    N = I = J = INDX = 0
    AT = [complex(0.0, 0.0)]*310
    BT = [complex(0.0, 0.0)]*304
    Z = [complex(0.0, 0.0)]*304
    DET = [0.0]*302
    def DELX(XA_f, XB_f): return abs((XA_f - XB_f).real) + abs((XA_f - XB_f).imag)
    N = 4
    NERR_[oNERR] = 0
    for J in range(1, N + 1):
        BT[J-1] = B[J-1]
    for I in range(1, 11):
        AT[I-1] = AP[I-1]
    cppfa((AT, 0), ([N], 0), (INFO_, 0))
    if INFO_[0] != 0:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[:4], KFAIL[:4]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    cppsl((AT, 0), ([N], 0), (BT, 0))
    INDX = 0
    for I in range(1, N + 1):
        if DELX(C[I-1], BT[I-1]) > 0.0001:
            INDX = INDX + 1
    if INDX != 0:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[10:14], KFAIL[11:19]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    for I in range(1, 11):
        AT[I-1] = AP[I-1]
    cppco((AT, 0), ([N], 0), (RCOND_, 0), (Z, 0), (INFO_, 0))
    R = abs(RCND - RCOND_[0])
    if R >= 0.0001:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[5:9], KFAIL[5:10]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    if INFO_[0] != 0:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[5:9], KFAIL[:4]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    cppdi((AT, 0), ([N], 0), (DET, 0), ([11], 0))
    INDX = 0
    for I in range(1, 3):
        if abs(DC[I-1] - DET[I-1]) > 0.0001:
            INDX = INDX + 1
    if INDX != 0:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[15:19], KFAIL[20:31]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    INDX = 0
    for I in range(1, 11):
        if DELX(AINV[I-1], AT[I-1]) > 0.0001:
            INDX = INDX + 1
    if INDX != 0:
        _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[15:19], KFAIL[32:39]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    if KPRINT >= 2 or NERR_[oNERR] != 0:
        _io.write(LUN, "/' * CPPQC - TEST FOR CPPFA, CPPCO, CPPSL AND CPPDI FOUND '   , I1, ' ERRORS.'/", [NERR_[oNERR]])
    return
