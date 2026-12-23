from .._rt import _io, exp, sqrt
from ..routines.d1mach import d1mach
from ..routines.davint import davint
from ..routines.xerclr import xerclr
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

def davnts(_LUN, _KPRINT, _IPASS):
    """Quick check for DAVINT."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IERR_ = [0]
    ANS_ = [0.0]
    KONTRL_ = [0]
    I = N = 0
    A = B = DEL = RN1 = SQB = TOL = TOL1 = XINT = 0.0
    FATAL = False
    X = [0.0]*801
    Y = [0.0]*801
    if KPRINT >= 2:
        _io.write(LUN, "'1' / ' DAVINT Quick Check'", [])
    IPASS_[oIPASS] = 1
    TOL = max(0.0001, sqrt(d1mach(([4], 0))))
    TOL1 = 0.01*TOL
    A = 0.0
    B = 5.0
    XINT = exp(5.0) - 1.0
    N = 500
    RN1 = float(N - 1)
    SQB = sqrt(B)
    DEL = 0.4*(B - A)/(N - 1)
    for I in range(1, N + 1):
        X[I-1] = SQB*sqrt(A + (I - 1)*(B - A)/RN1) + DEL
        Y[I-1] = exp(X[I-1])
    davint((X, 0), (Y, 0), ([N], 0), ([A], 0), ([B], 0), (ANS_, 0), (IERR_, 0))
    if abs(ANS_[0] - XINT) > TOL:
        IPASS_[oIPASS] = 0
        if KPRINT >= 3:
            _io.write(LUN, "/' FAILED ACCURACY TEST' /                                        ' IERR=', I2, 5X, 'COMPUTED ANS=', E20.11 / 14X,                  'CORRECT ANS=', D20.11, 5X, 'REQUESTED ERR=', D10.2", [IERR_[0], ANS_[0], XINT])
    X[0] = 0.0
    X[1] = 5.0
    Y[0] = 1.0
    Y[1] = 0.5
    A = -0.5
    B = 0.5
    XINT = 1.0
    davint((X, 0), (Y, 0), ([2], 0), ([A], 0), ([B], 0), (ANS_, 0), (IERR_, 0))
    if abs(ANS_[0] - XINT) > TOL1:
        IPASS_[oIPASS] = 0
        if KPRINT >= 3:
            _io.write(LUN, "/' FAILED ACCURACY TEST' /                                        ' IERR=', I2, 5X, 'COMPUTED ANS=', E20.11 / 14X,                  'CORRECT ANS=', D20.11, 5X, 'REQUESTED ERR=', D10.2", [IERR_[0], ANS_[0], XINT])
    if KPRINT >= 2:
        if IPASS_[oIPASS] == 1:
            if KPRINT >= 3:
                _io.write(LUN, "/ ' DAVINT passed both accuracy tests.'", [])
        else:
            _io.write(LUN, "/ ' DAVINT failed at least one accuracy test.'", [])
    xgetf((KONTRL_, 0))
    if KPRINT <= 2:
        xsetf(([0], 0))
    else:
        xsetf(([1], 0))
    FATAL = False
    xerclr()
    if KPRINT >= 3:
        _io.write(LUN, "/ ' Test error returns from DAVINT' /                             ' 4 error messages expected' /", [])
    for I in range(1, 21):
        X[I-1] = (I - 1)/19.0 - 0.01
        if I != 1:
            Y[I-1] = X[I-1]/(exp(X[I-1]) - 1.0)
    Y[0] = 1.0
    davint((X, 0), (Y, 0), ([20], 0), ([0.0], 0), ([1.0], 0), (ANS_, 0), (IERR_, 0))
    if IERR_[0] != 1:
        IPASS_[oIPASS] = 0
        FATAL = True
        if KPRINT >= 3:
            _io.write(LUN, "/' IERR =', I2, ' and it should =', I2 /", [IERR_[0], 1])
    xerclr()
    davint((X, 0), (Y, 0), ([20], 0), ([1.0], 0), ([0.0], 0), (ANS_, 0), (IERR_, 0))
    if IERR_[0] != 2:
        IPASS_[oIPASS] = 0
        FATAL = True
        if KPRINT >= 3:
            _io.write(LUN, "/' IERR =', I2, ' and it should =', I2 /", [IERR_[0], 2])
    if ANS_[0] != 0.0:
        IPASS_[oIPASS] = 0
        FATAL = True
        if KPRINT >= 3:
            _io.write(LUN, "1X, 'ANS .NE. 0'", [])
    xerclr()
    davint((X, 0), (Y, 0), ([1], 0), ([0.0], 0), ([1.0], 0), (ANS_, 0), (IERR_, 0))
    if IERR_[0] != 5:
        IPASS_[oIPASS] = 0
        FATAL = True
        if KPRINT >= 3:
            _io.write(LUN, "/' IERR =', I2, ' and it should =', I2 /", [IERR_[0], 5])
    if ANS_[0] != 0.0:
        IPASS_[oIPASS] = 0
        FATAL = True
        if KPRINT >= 3:
            _io.write(LUN, "1X, 'ANS .NE. 0'", [])
    xerclr()
    X[0] = 0.05263157894736842
    X[1] = 0.0
    davint((X, 0), (Y, 0), ([20], 0), ([0.0], 0), ([1.0], 0), (ANS_, 0), (IERR_, 0))
    if IERR_[0] != 4:
        IPASS_[oIPASS] = 0
        FATAL = True
        if KPRINT >= 3:
            _io.write(LUN, "/' IERR =', I2, ' and it should =', I2 /", [IERR_[0], 4])
    if ANS_[0] != 0.0:
        IPASS_[oIPASS] = 0
        FATAL = True
        if KPRINT >= 3:
            _io.write(LUN, "1X, 'ANS .NE. 0'", [])
    xerclr()
    X[0] = 0.0
    X[1] = 0.05263157894736842
    davint((X, 0), (Y, 0), ([20], 0), ([0.0], 0), ([0.01], 0), (ANS_, 0), (IERR_, 0))
    if IERR_[0] != 3:
        IPASS_[oIPASS] = 0
        FATAL = True
        if KPRINT >= 3:
            _io.write(LUN, "/' IERR =', I2, ' and it should =', I2 /", [IERR_[0], 3])
    if ANS_[0] != 0.0:
        IPASS_[oIPASS] = 0
        FATAL = True
        if KPRINT >= 3:
            _io.write(LUN, "1X, 'ANS .NE. 0'", [])
    xerclr()
    xsetf((KONTRL_, 0))
    if FATAL:
        if KPRINT >= 2:
            _io.write(LUN, "/ ' At least one incorrect argument test FAILED'", [])
    else:
        if KPRINT >= 3:
            _io.write(LUN, "/ ' All incorrect argument tests PASSED'", [])
    if IPASS_[oIPASS] == 1 and KPRINT >= 3:
        _io.write(LUN, "/' ***************DAVINT PASSED ALL TESTS***************'", [])
    if IPASS_[oIPASS] == 0 and KPRINT >= 2:
        _io.write(LUN, "/' ***************DAVINT FAILED SOME TESTS**************'", [])
    return
