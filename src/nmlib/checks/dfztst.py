from .._rt import _intrinsic, _io, atan, sqrt
from ..routines.d1mach import d1mach
from ..routines.dfzero import dfzero
from ..routines.xerclr import xerclr
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

def dfztst(_LUN, _KPRINT, _IPASS):
    """Quick check for DFZERO."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IFLAG_ = [0]
    KONTRL_ = [0]
    B_ = [0.0]
    C_ = [0.0]
    AE = PI = R = RE = TOL = 0.0
    FATAL = False
    if KPRINT >= 2:
        _io.write(LUN, "'1' / ' DFZERO QUICK CHECK'", [])
    IPASS_[oIPASS] = 1
    PI = 4.0*atan(1.0)
    RE = 1e-10
    AE = 1e-10
    TOL = max(1e-09, sqrt(d1mach(([4], 0))))
    B_[0] = 0.1
    C_[0] = 4.0
    R = C_[0] - B_[0]
    dfzero(_intrinsic('DSIN'), (B_, 0), (C_, 0), ([R], 0), ([RE], 0), ([AE], 0), (IFLAG_, 0))
    if abs(B_[0] - PI) <= TOL and abs(C_[0] - PI) <= TOL:
        if KPRINT >= 3:
            _io.write(LUN, "' Accuracy test ', A /                                            ' Example problem results:  (answer = PI),  B =', F20.14,         ' C =', F20.14 / ' IFLAG =', I2", ['PASSED', B_[0], C_[0], IFLAG_[0]])
    else:
        IPASS_[oIPASS] = 0
        if KPRINT >= 2:
            _io.write(LUN, "' Accuracy test ', A /                                            ' Example problem results:  (answer = PI),  B =', F20.14,         ' C =', F20.14 / ' IFLAG =', I2", ['FAILED', B_[0], C_[0], IFLAG_[0]])
    xgetf((KONTRL_, 0))
    if KPRINT <= 2:
        xsetf(([0], 0))
    else:
        xsetf(([1], 0))
    FATAL = False
    xerclr()
    if KPRINT >= 3:
        _io.write(LUN, "/ ' IFLAG 3 and 4 tests'", [])
    B_[0] = 1.0
    C_[0] = 2.0
    R = 0.5*(B_[0] + C_[0])
    dfzero(_intrinsic('DTAN'), (B_, 0), (C_, 0), (B_, 0), ([RE], 0), ([AE], 0), (IFLAG_, 0))
    if IFLAG_[0] != 3:
        IPASS_[oIPASS] = 0
        FATAL = True
        if KPRINT >= 2:
            _io.write(LUN, "/' IFLAG test FAILED.  IFLAG =', I2, ', but should ',             'have been', I2", [IFLAG_[0], 2])
    B_[0] = -3.0
    C_[0] = -0.1
    R = 0.5*(B_[0] + C_[0])
    dfzero(_intrinsic('DSIN'), (B_, 0), (C_, 0), ([R], 0), ([RE], 0), ([AE], 0), (IFLAG_, 0))
    if IFLAG_[0] != 4:
        IPASS_[oIPASS] = 0
        FATAL = True
        if KPRINT >= 2:
            _io.write(LUN, "/' IFLAG test FAILED.  IFLAG =', I2, ', but should ',             'have been', I2", [IFLAG_[0], 4])
    xerclr()
    xsetf((KONTRL_, 0))
    if FATAL:
        if KPRINT >= 2:
            _io.write(LUN, "/ ' At least IFLAG test failed'", [])
    else:
        if KPRINT >= 3:
            _io.write(LUN, "/ ' All IFLAG tests passed'", [])
    if IPASS_[oIPASS] == 1 and KPRINT >= 2:
        _io.write(LUN, "/' ***************DFZERO PASSED ALL TESTS**************'", [])
    if IPASS_[oIPASS] == 0 and KPRINT >= 1:
        _io.write(LUN, "/' ***************DFZERO FAILED SOME TESTS*************'", [])
    return
