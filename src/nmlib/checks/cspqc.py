from .._rt import _io
from ..routines.cspco import cspco
from ..routines.cspdi import cspdi
from ..routines.cspfa import cspfa
from ..routines.cspsl import cspsl

RCND = 0.58692
KPROG = 'SPFA SPCO SPSL SPDI'
KFAIL = 'INFO RCOND SOLUTION DETERMINANT INVERSE'
AP = [complex(2.0, 0.0), complex(0.0, -1.0), complex(2.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(3.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, -1.0), complex(4.0, 0.0)]
B = [complex(3.0, 2.0), complex(1.0, 1.0), complex(0.0, -4.0), complex(3.0, 0.0)]
C = [complex(1.0, 1.0), complex(0.0, 1.0), complex(0.0, -1.0), complex(1.0, 0.0)]
AINV = [complex(0.4, 0.0), complex(0.0, 0.2), complex(0.4, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.30769, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.07692), 
    complex(0.23077, 0.0)]
DC = [complex(6.5, 0.0), complex(1.0, 0.0)]

def cspqc(_LUN, _KPRINT, _NERR):
    """Quick check for CSPFA, CSPCO, CSPSL and CSPDI."""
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
    DET = [complex(0.0, 0.0)]*302
    Z = [complex(0.0, 0.0)]*304
    IPVT = [0]*304
    def DELX(XA_f, XB_f): return abs((XA_f - XB_f).real) + abs((XA_f - XB_f).imag)
    N = 4
    NERR_[oNERR] = 0
    for J in range(1, N + 1):
        BT[J-1] = B[J-1]
    for I in range(1, 11):
        AT[I-1] = AP[I-1]
    cspfa((AT, 0), ([N], 0), (IPVT, 0), (INFO_, 0))
    if INFO_[0] != 0:
        _io.write(LUN, "/'*** C', A, ' FAILURE - ERROR IN ', A", [KPROG[:4], KFAIL[:4]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    cspsl((AT, 0), ([N], 0), (IPVT, 0), (BT, 0))
    INDX = 0
    for I in range(1, N + 1):
        if DELX(C[I-1], BT[I-1]) > 0.0001:
            INDX = INDX + 1
    if INDX != 0:
        _io.write(LUN, "/'*** C', A, ' FAILURE - ERROR IN ', A", [KPROG[10:14], KFAIL[11:19]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    for I in range(1, 11):
        AT[I-1] = AP[I-1]
    cspco((AT, 0), ([N], 0), (IPVT, 0), (RCOND_, 0), (Z, 0))
    R = abs(RCND - RCOND_[0])
    if R >= 0.0001:
        _io.write(LUN, "/'*** C', A, ' FAILURE - ERROR IN ', A", [KPROG[5:9], KFAIL[5:10]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    cspdi((AT, 0), ([N], 0), (IPVT, 0), (DET, 0), (Z, 0), ([11], 0))
    INDX = 0
    for I in range(1, 3):
        if DELX(DC[I-1], DET[I-1]) > 0.0001:
            INDX = INDX + 1
    if INDX != 0:
        _io.write(LUN, "/'*** C', A, ' FAILURE - ERROR IN ', A", [KPROG[15:19], KFAIL[20:31]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    INDX = 0
    for I in range(1, 11):
        if DELX(AINV[I-1], AT[I-1]) > 0.0001:
            INDX = INDX + 1
    if INDX != 0:
        _io.write(LUN, "/'*** C', A, ' FAILURE - ERROR IN ', A", [KPROG[15:19], KFAIL[32:39]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    if KPRINT >= 2 or NERR_[oNERR] != 0:
        _io.write(LUN, "/' * CSPQC - TEST FOR CSPFA, CSPCO, CSPSL AND CSPDI FOUND '   , I1, ' ERRORS.'/", [NERR_[oNERR]])
    return
