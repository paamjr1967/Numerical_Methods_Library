from .._rt import _io, sqrt
from ..routines.r1mach import r1mach
from ..routines.sglss import sglss

AA = [1.0, 0.5, 1.0, 0.25, 0.0, 2.0, 0.0, 1.0, 2.0, -1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 2.0, -1.0, 0.0, 
    0.0, 1.0, 2.0, 0.0, -1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0]
BB = [3.0, 1.5, 2.0, 1.25, 1.0, 3.0, 3.0, 0.0]
XX = [0.9999999999999787, 1.000000000000007, 1.000000000000007, 0.0, 0.8095238095238102, 1.047619047619044, 
    1.095238095238081, 0.0, 0.7777777777777857, 1.444444444444429, 0.3333333333333393, 0.55555555555555, 
    0.3333333333333321, 0.0, -0.3333333333333286, 0.3333333333333286]
LIST = ['L', 'U']
INF = [0, 1, 0, 2]

def qcglss(_LUN, _KPRINT, _IPASS):
    """Quick check for SGLSS."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    INFO_ = [0]
    RNORM_ = [0.0]
    DELMAX = DELX = R = 0.0
    NERR = KPROG = KCASE = I = J = KK = 0
    A = [0.0]*316
    B = [0.0]*304
    WORK = [0.0]*320
    IWORK = [0]*307
    INFO_[0] = 0
    NERR = 0
    R = sqrt(r1mach(([4], 0)))
    if KPRINT >= 2:
        _io.write(LUN, "/' *    QCGLSS - QUICK CHECK FOR SGLSS (LLSIA AND ULSIA)'/", [])
    for KPROG in range(1, 3):
        for KCASE in range(1, 3):
            for I in range(1, 5):
                for J in range(1, 5):
                    A[I+J*4-5] = AA[I+J*4+KPROG*16-21]
                B[I-1] = BB[I+KPROG*4-5]
            if KCASE != 1:
                for I in range(2, 4):
                    for J in range(1, 5):
                        A[I+J*4-5] = A[J*4-4]
                    B[I-1] = B[0]
            INFO_[0] = 0
            if KPROG == 1:
                sglss((A, 0), ([4], 0), ([4], 0), ([3], 0), (B, 0), ([4], 0), ([1], 0), (RNORM_, 0), (WORK, 0), ([20], 0), (IWORK, 0), ([7], 0), (INFO_, 0))
            if KPROG == 2:
                sglss((A, 0), ([4], 0), ([3], 0), ([4], 0), (B, 0), ([4], 0), ([1], 0), (RNORM_, 0), (WORK, 0), ([20], 0), (IWORK, 0), ([7], 0), (INFO_, 0))
            KK = 2*(KPROG - 1) + KCASE
            DELMAX = 0.0
            for I in range(1, 5):
                DELX = abs(B[I-1] - XX[I+KK*4-5])
                DELMAX = max(DELMAX, DELX)
            if KPRINT >= 3:
                _io.write(LUN, "3X, A, 'LSIA, CASE ', I1, '.  MAX ABS ERROR OF', E11.4/", [LIST[KPROG-1], KCASE, DELMAX])
            if DELMAX >= R:
                NERR = NERR + 1
                if KPRINT >= 2:
                    _io.write(LUN, "'   PROBLEM WITH ', A, 'LSIA, CASE ', I1,                    '.  MAX ABS ERROR OF', E11.4/", [LIST[KPROG-1], KCASE, DELMAX])
            if KPRINT >= 3:
                _io.write(LUN, "3X, A, 'LSIA, CASE ', I1, '.  RNORM IS ', E11.4/", [LIST[KPROG-1], KCASE, RNORM_[0]])
            if RNORM_[0] > R:
                NERR = NERR + 1
                if KPRINT >= 2:
                    _io.write(LUN, "'   PROBLEM WITH ', A, 'LSIA, CASE ', I1,                    '.  RNORM (TOO LARGE) IS', E11.4/", [LIST[KPROG-1], KCASE, RNORM_[0]])
            if KPRINT >= 3:
                _io.write(LUN, "3X, A, 'LSIA, CASE ', I1, '.  INFO=', I1,                    ' (SHOULD = ', I1, ')'/", [LIST[KPROG-1], KCASE, INFO_[0], INF[KK-1]])
            if INFO_[0] != INF[KK-1]:
                NERR = NERR + 1
                if KPRINT >= 2:
                    _io.write(LUN, "'   PROBLEM WITH ', A, 'LSIA, CASE ', I1,                    '.  INFO=', I1, ' (SHOULD = ', I1, ')'/", [LIST[KPROG-1], KCASE, INFO_[0], INF[KK-1]])
    IPASS_[oIPASS] = 0
    if NERR == 0:
        IPASS_[oIPASS] = 1
    if NERR != 0 and KPRINT != 0:
        _io.write(LUN, "/' **** QCGLSS DETECTED A TOTAL OF ', I2,                    ' PROBLEMS WITH SGLSS. ****'/", [NERR])
    if NERR == 0 and KPRINT > 1:
        _io.write(LUN, "'     QCGLSS DETECTED NO PROBLEMS WITH SGLSS.'/", [])
    return
