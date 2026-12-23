from .._rt import _io
from ..routines.ctrco import ctrco
from ..routines.ctrdi import ctrdi
from ..routines.ctrsl import ctrsl

KPROG = 'TRFA TRCO TRSL TRDI'
KFAIL = 'INFO RCOND SOLUTION DETERMINANT INVERSE'
A = [complex(2.0, 0.0), complex(0.0, 1.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, -1.0), 
    complex(2.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(3.0, 0.0), complex(0.0, 1.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, -1.0), 
    complex(4.0, 0.0)]
B = [complex(2.0, 2.0), complex(-1.0, 3.0), complex(0.0, -3.0), complex(5.0, 0.0), complex(3.0, 2.0), 
    complex(0.0, 2.0), complex(0.0, -4.0), complex(4.0, 0.0)]
C = [complex(1.0, 1.0), complex(0.0, 1.0), complex(0.0, -1.0), complex(1.0, 0.0)]
AINV = [complex(0.5, 0.0), complex(0.0, -0.25), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, -1.0), 
    complex(0.5, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.33333, 0.0), complex(0.0, -0.083333), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, -1.0), complex(0.25, 0.0), complex(0.5, 0.0), complex(0.0, 1.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.25), complex(0.5, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.33333, 0.0), complex(0.0, 1.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.083333), complex(0.25, 0.0)]
DC = [complex(4.8, 0.0), complex(1.0, 0.0)]
RCND = [0.45695, 0.37047]

def ctrqc(_LUN, _KPRINT, _NERR):
    """Quick check for CTRFA, CTRCO, CTRSL and CTRDI."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    NERR_, oNERR = _NERR
    RCOND_ = [0.0]
    INFO_ = [0]
    XA = XB = complex(0.0, 0.0)
    R = 0.0
    LDA = N = I = J = INDX = JOB = K = KK = 0
    AT = [complex(0.0, 0.0)]*320
    BT = [complex(0.0, 0.0)]*304
    DET = [complex(0.0, 0.0)]*302
    Z = [complex(0.0, 0.0)]*304
    def DELX(XA_f, XB_f): return abs((XA_f - XB_f).real) + abs((XA_f - XB_f).imag)
    LDA = 5
    N = 4
    NERR_[oNERR] = 0
    for K in range(1, 3):
        for J in range(1, N + 1):
            BT[J-1] = B[J+K*4-5]
            for I in range(1, N + 1):
                AT[I+J*5-6] = A[I+J*4-5]
        JOB = K - 1
        ctrco((AT, 0), ([LDA], 0), ([N], 0), (RCOND_, 0), (Z, 0), ([JOB], 0))
        R = abs(RCND[K-1] - RCOND_[0])
        if R >= 0.0001:
            _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[5:9], KFAIL[5:10]])
            NERR_[oNERR] = NERR_[oNERR] + 1
        ctrsl((AT, 0), ([LDA], 0), ([N], 0), (BT, 0), ([JOB], 0), (INFO_, 0))
        if INFO_[0] != 0:
            _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[10:14], KFAIL[:4]])
            NERR_[oNERR] = NERR_[oNERR] + 1
        INDX = 0
        for I in range(1, N + 1):
            if DELX(C[I-1], BT[I-1]) > 0.0001:
                INDX = INDX + 1
        if INDX != 0:
            _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[10:14], KFAIL[11:19]])
            NERR_[oNERR] = NERR_[oNERR] + 1
        KK = 3 - K
        for J in range(1, N + 1):
            BT[J-1] = B[J+KK*4-5]
        JOB = 9 + K
        ctrsl((AT, 0), ([LDA], 0), ([N], 0), (BT, 0), ([JOB], 0), (INFO_, 0))
        if INFO_[0] != 0:
            _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[10:14], KFAIL[:4]])
            NERR_[oNERR] = NERR_[oNERR] + 1
        INDX = 0
        for I in range(1, N + 1):
            if DELX(C[I-1], BT[I-1]) > 0.0001:
                INDX = INDX + 1
        if INDX != 0:
            _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[10:14], KFAIL[11:19]])
            NERR_[oNERR] = NERR_[oNERR] + 1
        JOB = 109 + K
        ctrdi((AT, 0), ([LDA], 0), ([N], 0), (DET, 0), ([JOB], 0), (INFO_, 0))
        if INFO_[0] != 0:
            _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[15:19], KFAIL[:4]])
            NERR_[oNERR] = NERR_[oNERR] + 1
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
                if DELX(AINV[I+J*4+K*16-21], AT[I+J*5-6]) > 0.0001:
                    INDX = INDX + 1
        if INDX != 0:
            _io.write(LUN, "/' *** C', A, ' FAILURE - ERROR IN ', A", [KPROG[15:19], KFAIL[32:39]])
            NERR_[oNERR] = NERR_[oNERR] + 1
    if KPRINT >= 2 or NERR_[oNERR] != 0:
        _io.write(LUN, "/' * CTRQC - TEST FOR CTRCO, CTRSL AND CTRDI FOUND '          , I2, ' ERRORS.'/", [NERR_[oNERR]])
    return
