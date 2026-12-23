from .._rt import _io, _pow
from ..routines.r1mach import r1mach
from ..routines.snbfs import snbfs
from ..routines.snbir import snbir
from ..routines.spofs import spofs
from ..routines.spoir import spoir

A = [5.0, 4.0, 1.0, 1.0, 4.0, 5.0, 1.0, 1.0, 1.0, 1.0, 4.0, 2.0, 1.0, 1.0, 2.0, 4.0]
LIST = ['POFS', 'POIR', 'NBFS', 'NBIR']

def sqck(_LUN, _KPRINT, _NERR):
    """Quick check for SPOFS, SPOIR, SNBFS and SNBIR."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    NERR_, oNERR = _NERR
    IND_ = [0]
    R = DELX = DELMAX = SIGN = 0.0
    LDA = N = ML = MU = I = J = J1 = J2 = JD = MLP = K = KCASE = 0
    KPROG = 0
    AT = [0.0]*320
    ABE = [0.0]*335
    ABET = [0.0]*335
    B = [0.0]*304
    BT = [0.0]*304
    C = [0.0]*304
    WORK = [0.0]*335
    IWORK = [0]*304
    if KPRINT >= 3:
        _io.write(LUN, "/' *    SQCK - QUICK CHECK FOR SPOFS, SPOIR, SNBFS AND ',    'SNBIR'/", [])
    LDA = 5
    N = 4
    ML = 2
    MU = 1
    JD = 2*ML + MU + 1
    NERR_[oNERR] = 0
    R = _pow(r1mach(([4], 0)), 0.8)
    SIGN = 1.0
    for I in range(1, N + 1):
        C[I-1] = SIGN/I
        SIGN = -SIGN
    for KCASE in range(1, 3):
        for KPROG in range(1, 5):
            for I in range(1, N + 1):
                B[I-1] = 0.0
            if KPROG <= 2:
                for I in range(1, N + 1):
                    for J in range(1, N + 1):
                        B[I-1] = B[I-1] + A[I+J*4-5]*C[J-1]
            else:
                for J in range(1, JD + 1):
                    for I in range(1, N + 1):
                        ABE[I+J*5-6] = 0.0
                MLP = ML + 1
                for I in range(1, N + 1):
                    J1 = max(1, I - ML)
                    J2 = min(N, I + MU)
                    for J in range(J1, J2 + 1):
                        K = J - I + MLP
                        ABE[I+K*5-6] = A[I+J*4-5]
                        B[I-1] = B[I-1] + A[I+J*4-5]*C[J-1]
            for I in range(1, N + 1):
                BT[I-1] = B[I-1]
                for J in range(1, N + 1):
                    AT[I+J*5-6] = A[I+J*4-5]
            for J in range(1, JD + 1):
                for I in range(1, N + 1):
                    ABET[I+J*5-6] = ABE[I+J*5-6]
            if KCASE == 2:
                for J in range(1, N + 1):
                    AT[J*5-5] = 0.0
                for J in range(1, JD + 1):
                    ABET[J*5-5] = 0.0
            if KPROG == 1:
                spofs((AT, 0), ([LDA], 0), ([N], 0), (BT, 0), ([1], 0), (IND_, 0), (WORK, 0))
            if KPROG == 2:
                spoir((AT, 0), ([LDA], 0), ([N], 0), (BT, 0), ([1], 0), (IND_, 0), (WORK, 0))
            if KPROG == 3:
                snbfs((ABET, 0), ([LDA], 0), ([N], 0), ([ML], 0), ([MU], 0), (BT, 0), ([1], 0), (IND_, 0), (WORK, 0), (IWORK, 0))
            if KPROG == 4:
                snbir((ABET, 0), ([LDA], 0), ([N], 0), ([ML], 0), ([MU], 0), (BT, 0), ([1], 0), (IND_, 0), (WORK, 0), (IWORK, 0))
            if KCASE == 1:
                DELMAX = 0.0
                for I in range(1, N + 1):
                    DELX = abs(BT[I-1] - C[I-1])
                    DELMAX = max(DELMAX, DELX)
                if R <= DELMAX:
                    NERR_[oNERR] = NERR_[oNERR] + 1
                    _io.write(LUN, "'   PROBLEM WITH S', A, ', CASE ', I1,                     '.  MAX ABS ERROR OF', E11.4/", [LIST[KPROG-1], KCASE, DELMAX])
            else:
                if IND_[0] != -4:
                    NERR_[oNERR] = NERR_[oNERR] + 1
                    _io.write(LUN, "'   PROBLEM WITH S', A, ', CASE ', I1, '.  IND = ', I2,     ' INSTEAD OF -4'/", [LIST[KPROG-1], KCASE, IND_[0]])
    if NERR_[oNERR] != 0:
        _io.write(LUN, "/' **** SQCK DETECTED A TOTAL OF ', I2,' PROBLEMS. ****'/", [NERR_[oNERR]])
    if KPRINT >= 2 and NERR_[oNERR] == 0:
        _io.write(LUN, "'     SQCK DETECTED NO PROBLEMS.'/", [])
    return
