from .._rt import _io
from ..routines.csvdc import csvdc

KFAIL = 'S E U V INFO'
A = [complex(2.0, 0.0), complex(0.0, 1.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, -1.0), 
    complex(2.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(3.0, 0.0), complex(0.0, 1.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, -1.0), 
    complex(4.0, 0.0)]
SC = [complex(4.61803, 0.0), complex(3.0, 0.0), complex(2.38197, 0.0), complex(1.0, 0.0)]
EC = [complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0)]
UVC = [complex(0.0, 0.0), complex(0.0, 0.0), complex(-0.52573, 0.0), complex(0.0, -0.85065), 
    complex(0.70711, 0.0), complex(0.0, 0.70711), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(-0.85065, 0.0), complex(0.0, 0.52573), complex(-0.70711, 0.0), 
    complex(0.0, 0.70711), complex(0.0, 0.0), complex(0.0, 0.0)]

def csvqc(_LUN, _KPRINT, _NERR):
    """Quick check for CSVDC."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    NERR_, oNERR = _NERR
    INFO_ = [0]
    X1 = X2 = complex(0.0, 0.0)
    LDX = N = P = LDU = LDV = JOB = I = J = KONE = 0
    WORK = [complex(0.0, 0.0)]*304
    S = [complex(0.0, 0.0)]*304
    E = [complex(0.0, 0.0)]*304
    U = [complex(0.0, 0.0)]*316
    V = [complex(0.0, 0.0)]*316
    AT = [complex(0.0, 0.0)]*320
    INDX = [0]*304
    def DELX(X1_f, X2_f): return abs((X1_f - X2_f).real) + abs((X1_f - X2_f).imag)
    N = 4
    P = 4
    LDX = 5
    LDU = 4
    LDV = 4
    NERR_[oNERR] = 0
    JOB = 11
    for J in range(1, N + 1):
        for I in range(1, N + 1):
            AT[I+J*5-6] = A[I+J*4-5]
    for I in range(1, 5):
        INDX[I-1] = 0
    csvdc((AT, 0), ([LDX], 0), ([N], 0), ([P], 0), (S, 0), (E, 0), (U, 0), ([LDU], 0), (V, 0), ([LDV], 0), (WORK, 0), ([JOB], 0), (INFO_, 0))
    for J in range(1, N + 1):
        if DELX(S[J-1], SC[J-1]) > 0.0001:
            INDX[0] = INDX[0] + 1
        if DELX(E[J-1], EC[J-1]) > 0.0001:
            INDX[1] = INDX[1] + 1
        for I in range(1, N + 1):
            if DELX(U[I+J*4-5], UVC[I+J*4-5]) > 0.0001:
                INDX[2] = INDX[2] + 1
            if DELX(V[I+J*4-5], UVC[I+J*4-5]) > 0.0001:
                INDX[3] = INDX[3] + 1
    for I in range(1, 5):
        KONE = 2*I - 1
        if INDX[I-1] != 0:
            _io.write(LUN, "/' *** CSVQC FAILURE - ERROR IN ', A", [KFAIL[KONE - 1:KONE]])
            NERR_[oNERR] = NERR_[oNERR] + 1
    if INFO_[0] != 0:
        _io.write(LUN, "/' *** CSVQC FAILURE - ERROR IN ', A", [KFAIL[8:12]])
        NERR_[oNERR] = NERR_[oNERR] + 1
    if KPRINT >= 2 or NERR_[oNERR] != 0:
        _io.write(LUN, "/' * CSVQC - TEST FOR CSVDC FOUND ', I1, ' ERRORS.'/", [NERR_[oNERR]])
    return
