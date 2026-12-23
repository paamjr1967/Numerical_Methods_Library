from .._rt import _io
from ..routines.cchdc import cchdc

INFOC = 4
KFAIL = 'FACTORING JPVT INFO '
A = [complex(2.0, 0.0), complex(0.0, 1.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, -1.0), 
    complex(2.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(3.0, 0.0), complex(0.0, 1.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, -1.0), 
    complex(4.0, 0.0)]
AF = [complex(1.73205, 0.0), complex(0.0, 1.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, -0.57735), 
    complex(1.91485, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(1.41421, 0.0), complex(0.0, 1.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, -0.70711), 
    complex(1.22475, 0.0)]
JPVT = [0, -1, 1, 0]
JPVTC = [3, 4, 1, 2]

def cchqc(_LUN, _KPRINT, _NERR):
    """Quick check for CCHDC."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    NERR_, oNERR = _NERR
    INFO_ = [0]
    LDA = P = JOB = I = J = INDX = 0
    DELX = 0.0
    WORK = [complex(0.0, 0.0)]*304
    AT = [complex(0.0, 0.0)]*320
    JPVTT = [0]*304
    JOB = 1
    LDA = 5
    P = 4
    NERR_[oNERR] = 0
    for J in range(1, P + 1):
        JPVTT[J-1] = JPVT[J-1]
        for I in range(1, P + 1):
            AT[I+J*5-6] = A[I+J*4-5]
    cchdc((AT, 0), ([LDA], 0), ([P], 0), (WORK, 0), (JPVTT, 0), ([JOB], 0), (INFO_, 0))
    INDX = 0
    for J in range(1, P + 1):
        for I in range(1, P + 1):
            DELX = abs((AT[I+J*5-6] - AF[I+J*4-5]).real) + abs((AT[I+J*5-6] - AF[I+J*4-5]).imag)
            if DELX > 0.0001:
                INDX = INDX + 1
    if INDX != 0:
        _io.write(LUN, "/' *** CCHDC FAILURE - ERROR IN ', A", [KFAIL[:9]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    INDX = 0
    for I in range(1, P + 1):
        if JPVTT[I-1] != JPVTC[I-1]:
            INDX = INDX + 1
    if INDX != 0:
        _io.write(LUN, "/' *** CCHDC FAILURE - ERROR IN ', A", [KFAIL[10:14]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    if INFO_[0] != INFOC:
        _io.write(LUN, "/' *** CCHDC FAILURE - ERROR IN ', A", [KFAIL[15:19]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    if KPRINT >= 2 or NERR_[oNERR] != 0:
        _io.write(LUN, "/' * CCHQC - TEST FOR CCHDC FOUND ', I1, ' ERRORS.'/         6X, '(NO TEST FOR CCHUD, CCHDD OR CCHEX)'/", [NERR_[oNERR]])
    return
