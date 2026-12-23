from .._rt import _io
from ..routines.cgtsl import cgtsl

KFAIL = 'INFO SOLUTION'
C = [complex(0.0, 0.0), complex(0.0, 1.0), complex(0.0, 0.0), complex(0.0, 1.0)]
D = [complex(2.0, 0.0), complex(2.0, 0.0), complex(3.0, 0.0), complex(4.0, 0.0)]
E = [complex(0.0, -1.0), complex(0.0, 0.0), complex(0.0, -1.0), complex(0.0, 0.0)]
B = [complex(3.0, 2.0), complex(-1.0, 3.0), complex(0.0, -4.0), complex(5.0, 0.0)]
CX = [complex(1.0, 1.0), complex(0.0, 1.0), complex(0.0, -1.0), complex(1.0, 0.0)]

def cgtqc(_LUN, _KPRINT, _NERR):
    """Quick check for CGTSL."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    NERR_, oNERR = _NERR
    INFO_ = [0]
    N = I = INDX = 0
    DELX = 0.0
    CT = [complex(0.0, 0.0)]*304
    DT = [complex(0.0, 0.0)]*304
    ET = [complex(0.0, 0.0)]*304
    BT = [complex(0.0, 0.0)]*304
    N = 4
    NERR_[oNERR] = 0
    for I in range(1, N + 1):
        CT[I-1] = C[I-1]
        DT[I-1] = D[I-1]
        ET[I-1] = E[I-1]
        BT[I-1] = B[I-1]
    cgtsl(([N], 0), (CT, 0), (DT, 0), (ET, 0), (BT, 0), (INFO_, 0))
    if INFO_[0] != 0:
        _io.write(LUN, "/' *** CGTSL FAILURE - ERROR IN ', A", [KFAIL[:4]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    INDX = 0
    for I in range(1, N + 1):
        DELX = abs((BT[I-1] - CX[I-1]).real) + abs((BT[I-1] - CX[I-1]).imag)
        if DELX > 0.0001:
            INDX = INDX + 1
    if INDX != 0:
        _io.write(LUN, "/' *** CGTSL FAILURE - ERROR IN ', A", [KFAIL[5:13]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    if KPRINT >= 2 or NERR_[oNERR] != 0:
        _io.write(LUN, "/' * CGTQC - TEST FOR CGTSL FOUND ', I1, ' ERRORS.'/", [NERR_[oNERR]])
    return
