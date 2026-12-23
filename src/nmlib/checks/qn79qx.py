from .._rt import _io, atan, exp, sqrt
from .fqd1 import fqd1
from .fqd2 import fqd2
from ..routines.qnc79 import qnc79
from ..routines.r1mach import r1mach
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

def qn79qx(_LUN, _KPRINT, _IPASS):
    """Quick check for QNC79."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IERR_ = [0]
    NFCT_ = [0]
    ANS_ = [0.0]
    KONTRL_ = [0]
    A = B = COR = ERR = REQ = TOL = 0.0
    FATAL = False
    if KPRINT >= 2:
        _io.write(LUN, "'1' / ' QNC79 Quick Check'", [])
    TOL = sqrt(r1mach(([4], 0)))
    IPASS_[oIPASS] = 1
    A = 1.0
    B = 4.0
    ERR = TOL/100.0
    qnc79(fqd1, ([A], 0), ([B], 0), ([ERR], 0), (ANS_, 0), (IERR_, 0), (NFCT_, 0))
    COR = 2.0
    if abs(ANS_[0] - COR) <= TOL and IERR_[0] == 1:
        if KPRINT >= 3:
            _io.write(LUN, "/ ' Accuracy test of QNC79 ', A /                                 ' A = ', F10.5, '   B = ', F10.5 /                                ' Computed result = ', E14.7, '   Exact result = ',               E14.7 /                                                           ' Tolerance = ', E14.7, '   IERR = ', I2,                         '   Number of function evals = ', I5 /", ['PASSED', A, B, ANS_[0], COR, ERR, IERR_[0], NFCT_[0]])
    else:
        IPASS_[oIPASS] = 0
        if KPRINT >= 2:
            _io.write(LUN, "/ ' Accuracy test of QNC79 ', A /                                 ' A = ', F10.5, '   B = ', F10.5 /                                ' Computed result = ', E14.7, '   Exact result = ',               E14.7 /                                                           ' Tolerance = ', E14.7, '   IERR = ', I2,                         '   Number of function evals = ', I5 /", ['FAILED', A, B, ANS_[0], COR, ERR, IERR_[0], NFCT_[0]])
    A = 0.0
    B = 4.0*atan(1.0)
    ERR = TOL/10.0
    qnc79(fqd2, ([A], 0), ([B], 0), ([ERR], 0), (ANS_, 0), (IERR_, 0), (NFCT_, 0))
    COR = (exp(B) - 1.0)/101.0
    if abs(ANS_[0] - COR) <= TOL and IERR_[0] == 1:
        if KPRINT >= 3:
            _io.write(LUN, "/ ' Accuracy test of QNC79 ', A /                                 ' A = ', F10.5, '   B = ', F10.5 /                                ' Computed result = ', E14.7, '   Exact result = ',               E14.7 /                                                           ' Tolerance = ', E14.7, '   IERR = ', I2,                         '   Number of function evals = ', I5 /", ['PASSED', A, B, ANS_[0], COR, ERR, IERR_[0], NFCT_[0]])
    else:
        IPASS_[oIPASS] = 0
        if KPRINT >= 2:
            _io.write(LUN, "/ ' Accuracy test of QNC79 ', A /                                 ' A = ', F10.5, '   B = ', F10.5 /                                ' Computed result = ', E14.7, '   Exact result = ',               E14.7 /                                                           ' Tolerance = ', E14.7, '   IERR = ', I2,                         '   Number of function evals = ', I5 /", ['FAILED', A, B, ANS_[0], COR, ERR, IERR_[0], NFCT_[0]])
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
    ERR = 100.0*r1mach(([4], 0))
    REQ = ERR
    qnc79(fqd1, ([A], 0), ([B], 0), ([ERR], 0), (ANS_, 0), (IERR_, 0), (NFCT_, 0))
    if IERR_[0] == 2:
        if KPRINT >= 3:
            _io.write(LUN, "' Test of QNC79 ', A /                                            ' REQ =', E10.2, 5X, 'ANS =', E20.13, 5X, 'IERR =', I2,           5X, 'should be 2' /                                               ' ERR =', E10.2, ' CORRECT =' ,E20.13 /", ['PASSED', REQ, ANS_[0], IERR_[0], ERR, COR])
    else:
        if KPRINT >= 2:
            _io.write(LUN, "' Test of QNC79 ', A /                                            ' REQ =', E10.2, 5X, 'ANS =', E20.13, 5X, 'IERR =', I2,           5X, 'should be 2' /                                               ' ERR =', E10.2, ' CORRECT =' ,E20.13 /", ['FAILED', REQ, ANS_[0], IERR_[0], ERR, COR])
        IPASS_[oIPASS] = 0
        FATAL = True
    A = 2.0
    B = A*(1.0 + r1mach(([4], 0)))
    COR = 0.0
    ERR = TOL
    qnc79(fqd1, ([A], 0), ([B], 0), ([ERR], 0), (ANS_, 0), (IERR_, 0), (NFCT_, 0))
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
        _io.write(LUN, "/' ***************QNC79 PASSED ALL TESTS****************'", [])
    if IPASS_[oIPASS] == 0 and KPRINT >= 2:
        _io.write(LUN, "/' ***************QNC79 FAILED SOME TESTS***************'", [])
    return
