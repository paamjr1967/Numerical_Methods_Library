from .._rt import _io, atan, exp, sqrt
from ..routines.d1mach import d1mach
from .dfqd1 import dfqd1
from .dfqd2 import dfqd2
from ..routines.dqnc79 import dqnc79
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

def dqn79q(_LUN, _KPRINT, _IPASS):
    """Quick check for DQNC79."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IERR_ = [0]
    KONTRL_ = [0]
    NFCT_ = [0]
    ANS_ = [0.0]
    A = B = COR = ERR = REQ = TOL = 0.0
    FATAL = False
    if KPRINT >= 2:
        _io.write(LUN, "'1' / ' DQNC79 Quick Check'", [])
    TOL = sqrt(d1mach(([4], 0)))
    IPASS_[oIPASS] = 1
    A = 1.0
    B = 4.0
    ERR = TOL/100.0
    dqnc79(dfqd1, ([A], 0), ([B], 0), ([ERR], 0), (ANS_, 0), (IERR_, 0), (NFCT_, 0))
    COR = 2.0
    if abs(ANS_[0] - COR) <= TOL and IERR_[0] == 1:
        if KPRINT >= 3:
            _io.write(LUN, "/ ' Accuracy test of DQNC79 ', A /                                ' A = ', F10.5, '   B = ', F10.5 /                                ' Computed result = ', D14.7, '   Exact result = ',               D14.7 /                                                           ' Tolerance = ', D14.7, '   IERR = ', I2,                         '   Number of function evals = ', I5 /", ['PASSED', A, B, ANS_[0], COR, ERR, IERR_[0], NFCT_[0]])
    else:
        IPASS_[oIPASS] = 0
        if KPRINT >= 2:
            _io.write(LUN, "/ ' Accuracy test of DQNC79 ', A /                                ' A = ', F10.5, '   B = ', F10.5 /                                ' Computed result = ', D14.7, '   Exact result = ',               D14.7 /                                                           ' Tolerance = ', D14.7, '   IERR = ', I2,                         '   Number of function evals = ', I5 /", ['FAILED', A, B, ANS_[0], COR, ERR, IERR_[0], NFCT_[0]])
    A = 0.0
    B = 4.0*atan(1.0)
    ERR = TOL/10.0
    dqnc79(dfqd2, ([A], 0), ([B], 0), ([ERR], 0), (ANS_, 0), (IERR_, 0), (NFCT_, 0))
    COR = (exp(B) - 1.0)/101.0
    if abs(ANS_[0] - COR) <= TOL and IERR_[0] == 1:
        if KPRINT >= 3:
            _io.write(LUN, "/ ' Accuracy test of DQNC79 ', A /                                ' A = ', F10.5, '   B = ', F10.5 /                                ' Computed result = ', D14.7, '   Exact result = ',               D14.7 /                                                           ' Tolerance = ', D14.7, '   IERR = ', I2,                         '   Number of function evals = ', I5 /", ['PASSED', A, B, ANS_[0], COR, ERR, IERR_[0], NFCT_[0]])
    else:
        IPASS_[oIPASS] = 0
        if KPRINT >= 2:
            _io.write(LUN, "/ ' Accuracy test of DQNC79 ', A /                                ' A = ', F10.5, '   B = ', F10.5 /                                ' Computed result = ', D14.7, '   Exact result = ',               D14.7 /                                                           ' Tolerance = ', D14.7, '   IERR = ', I2,                         '   Number of function evals = ', I5 /", ['FAILED', A, B, ANS_[0], COR, ERR, IERR_[0], NFCT_[0]])
    xgetf((KONTRL_, 0))
    if KPRINT <= 2:
        xsetf(([0], 0))
    else:
        xsetf(([1], 0))
    FATAL = False
    if KPRINT >= 3:
        _io.write(LUN, "/ ' Test error returns' /                                         ' 2 error messages expected' /", [])
    A = 0.0
    B = 1.0
    COR = 2.0
    ERR = 100.0*d1mach(([4], 0))
    REQ = ERR
    dqnc79(dfqd1, ([A], 0), ([B], 0), ([ERR], 0), (ANS_, 0), (IERR_, 0), (NFCT_, 0))
    if IERR_[0] == 2:
        if KPRINT >= 3:
            _io.write(LUN, "' Test of DQNC79 ', A /                                           ' REQ =', D10.2, 5X, 'ANS =', D20.13, 5X, 'IERR =', I2,           5X, 'should be 2' /                                               ' ERR =', D10.2, ' CORRECT =' ,D20.13 /", ['PASSED', REQ, ANS_[0], IERR_[0], ERR, COR])
    else:
        if KPRINT >= 2:
            _io.write(LUN, "' Test of DQNC79 ', A /                                           ' REQ =', D10.2, 5X, 'ANS =', D20.13, 5X, 'IERR =', I2,           5X, 'should be 2' /                                               ' ERR =', D10.2, ' CORRECT =' ,D20.13 /", ['FAILED', REQ, ANS_[0], IERR_[0], ERR, COR])
        IPASS_[oIPASS] = 0
        FATAL = True
    A = 2.0
    B = A*(1.0 + d1mach(([4], 0)))
    COR = 0.0
    ERR = TOL
    dqnc79(dfqd1, ([A], 0), ([B], 0), ([ERR], 0), (ANS_, 0), (IERR_, 0), (NFCT_, 0))
    if IERR_[0] == -1 and ANS_[0] == 0.0:
        if KPRINT >= 3:
            _io.write(LUN, "' Test of A and B nearly equal ', A", ['PASSED'])
    else:
        IPASS_[oIPASS] = 0
        FATAL = True
        if KPRINT >= 2:
            _io.write(LUN, "' Test of A and B nearly equal ', A", ['FAILED'])
    xsetf((KONTRL_, 0))
    if FATAL:
        if KPRINT >= 2:
            _io.write(LUN, "/ ' At least one incorrect argument test FAILED'", [])
    else:
        if KPRINT >= 3:
            _io.write(LUN, "/ ' All incorrect argument tests PASSED'", [])
    if IPASS_[oIPASS] == 1 and KPRINT >= 3:
        _io.write(LUN, "/' ***************DQNC79 PASSED ALL TESTS***************'", [])
    if IPASS_[oIPASS] == 0 and KPRINT >= 2:
        _io.write(LUN, "/' ***************DQNC79 FAILED SOME TESTS**************'", [])
    return
