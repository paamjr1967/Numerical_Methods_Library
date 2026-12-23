from .._rt import _io, sqrt
from ..routines.cpqr79 import cpqr79
from ..routines.numxer import numxer
from .pass_ import pass_
from ..routines.r1mach import r1mach
from ..routines.xerclr import xerclr
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

CHK2 = complex(-2.0, -1.0)
COEFF1 = [complex(1.0, 0.0), complex(-7.0, -2.0), complex(8.0, 6.0), complex(28.0, 8.0), complex(-49.0, -24.0), 
    complex(7.0, 2.0), complex(-8.0, -6.0), complex(-28.0, -8.0), complex(48.0, 24.0)]
COEFF2 = [complex(1.0, 1.0), complex(1.0, 3.0)]
COEFF3 = [complex(0.0, 0.0), complex(1.0, 3.0)]
CHK1 = [complex(4.0, 2.0), complex(3.0, 0.0), complex(-2.0, 0.0), complex(2.0, 0.0), complex(0.0, -1.0), 
    complex(-1.0, 0.0), complex(0.0, 1.0), complex(1.0, 0.0)]

def cqrtst(_LUN, _KPRINT, _IPASS):
    """Quick check for CPQR79."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IERR_ = [0]
    KONTRL_ = [0]
    NERR_ = [0]
    FATAL = False
    TOL = 0.0
    I = J = 0
    ITEST = [0]*302
    ITMP = [0]*307
    WORK = [0.0]*444
    ROOT = [complex(0.0, 0.0)]*308
    _j = 0
    if KPRINT >= 2:
        _io.write(LUN, "'1', /,' CPQR79 QUICK CHECK'", [])
    TOL = sqrt(r1mach(([4], 0)))
    IPASS_[oIPASS] = 1
    cpqr79(([8], 0), (COEFF1, 0), (ROOT, 0), (IERR_, 0), (WORK, 0))
    for I in range(1, 8):
        ITMP[I-1] = 0
    for I in range(1, 8):
        for J in range(1, 8):
            if abs(ROOT[I-1] - CHK1[J-1]) <= TOL:
                ITMP[J-1] = 1
                _j = 30
                break
        if _j:
            _j = 0; continue
    ITEST[0] = 1
    for I in range(1, 8):
        ITEST[0] = ITEST[0]*ITMP[I-1]
    if KPRINT >= 3 or KPRINT >= 2 and ITEST[0] == 0:
        _io.write(LUN, "/, ' CHECK REAL AND IMAGINARY PARTS OF ROOT' /                      ' COEFFICIENTS'", [])
        _io.write(LUN, '/ (I6, 3X, 1P, 2E22.14)', [*[_x for J_i in range(1, 9 + 1) for _x in [J_i, COEFF1[J_i-1]]]])
        _io.write(LUN, "// 25X, 'TABLE of ROOTS' //                                       '   ROOT         REAL  PART', 12X, 'IMAG  PART' /                 '  NUMBER', 8X, 2(' of  ZERO ', 12X)", [])
        _io.write(LUN, 'I6, 3X, 1P, 2E22.14', [*[_x for J_i in range(1, 7 + 1) for _x in [J_i, ROOT[J_i-1]]]])
    if KPRINT >= 2:
        pass_(_LUN, ([1], 0), (ITEST, 0))
    cpqr79(([1], 0), (COEFF2, 0), (ROOT, 0), (IERR_, 0), (WORK, 0))
    ITEST[1] = 1
    if abs(ROOT[0] - CHK2) > TOL:
        ITEST[1] = 0
    if KPRINT >= 3 or KPRINT >= 2 and ITEST[0] == 0:
        _io.write(LUN, "/, ' TEST SUBSEQUENT RELATED CALL'", [])
        _io.write(LUN, "/, ' CHECK REAL AND IMAGINARY PARTS OF ROOT' /                      ' COEFFICIENTS'", [])
        _io.write(LUN, '/ (I6, 3X, 1P, 2E22.14)', [*[_x for J_i in range(1, 2 + 1) for _x in [J_i, COEFF2[J_i-1]]]])
        _io.write(LUN, "// 25X, 'TABLE of ROOTS' //                                       '   ROOT         REAL  PART', 12X, 'IMAG  PART' /                 '  NUMBER', 8X, 2(' of  ZERO ', 12X)", [])
        _io.write(LUN, 'I6, 3X, 1P, 2E22.14', [*[_x for J_i in range(1, 1 + 1) for _x in [J_i, ROOT[J_i-1]]]])
    if KPRINT >= 2:
        pass_(_LUN, ([2], 0), (ITEST, 1))
    xgetf((KONTRL_, 0))
    if KPRINT <= 2:
        xsetf(([0], 0))
    else:
        xsetf(([1], 0))
    FATAL = False
    xerclr()
    if KPRINT >= 3:
        _io.write(LUN, "// ' TRIGGER 2 ERROR CONDITIONS' //", [])
    cpqr79(([0], 0), (COEFF2, 0), (ROOT, 0), (IERR_, 0), (WORK, 0))
    if numxer((NERR_, 0)) != 3:
        FATAL = True
    xerclr()
    cpqr79(([2], 0), (COEFF3, 0), (ROOT, 0), (IERR_, 0), (WORK, 0))
    if numxer((NERR_, 0)) != 2:
        FATAL = True
    xerclr()
    xsetf((KONTRL_, 0))
    if FATAL:
        IPASS_[oIPASS] = 0
        if KPRINT >= 2:
            _io.write(LUN, "/ ' AT LEAST ONE INCORRECT ARGUMENT TEST FAILED'", [])
    else:
        if KPRINT >= 3:
            _io.write(LUN, "/ ' ALL INCORRECT ARGUMENT TESTS PASSED'", [])
    IPASS_[oIPASS] = IPASS_[oIPASS]*ITEST[0]*ITEST[1]
    if IPASS_[oIPASS] == 1 and KPRINT > 1:
        _io.write(LUN, "/' **************CPQR79 PASSED ALL TESTS**************'", [])
    if IPASS_[oIPASS] == 0 and KPRINT != 0:
        _io.write(LUN, "/' **************CPQR79 FAILED SOME TESTS*************'", [])
    return
