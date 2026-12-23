from .._rt import _io
from ..routines.chfdv import chfdv
from ..routines.chfev import chfev
from .comp import comp
from ..routines.pchfd import pchfd
from ..routines.pchfe import pchfe
from ..routines.xerdmp import xerdmp
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

def everck(_LOUT, _KPRINT, _FAIL):
    """Test error returns from PCHIP evaluators for PCHQK1."""
    LOUT = _LOUT[0][_LOUT[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    FAIL_, oFAIL = _FAIL
    IERR_ = [0]
    KONTRL_ = [0]
    DUM_ = [0.0]
    SKIP_ = [False]
    I = NERR = 0
    TEMP = 0.0
    NEXT = [0]*302
    D = [0.0]*310
    F = [0.0]*310
    X = [0.0]*310
    NERR = 0
    xgetf((KONTRL_, 0))
    if KPRINT <= 2:
        xsetf(([0], 0))
    else:
        xsetf(([1], 0))
    if KPRINT >= 3:
        _io.write(LOUT, "'1'//10X,'TEST ERROR RETURNS'", [])
    if KPRINT >= 2:
        _io.write(LOUT, "//10X,'EVERCK RESULTS'/10X,'--------------'", [])
    if KPRINT >= 3:
        _io.write(LOUT, "/' THIS CALL SHOULD RETURN IERR =',I3", [-1])
    chfev(([0.0], 0), ([1.0], 0), ([3.0], 0), ([7.0], 0), ([3.0], 0), ([6.0], 0), ([0], 0), (DUM_, 0), (DUM_, 0), (NEXT, 0), (IERR_, 0))
    if not comp((IERR_, 0), ([-1], 0), _LOUT, _KPRINT):
        NERR = NERR + 1
    if KPRINT >= 3:
        _io.write(LOUT, "/' THIS CALL SHOULD RETURN IERR =',I3", [-2])
    chfev(([1.0], 0), ([1.0], 0), ([3.0], 0), ([7.0], 0), ([3.0], 0), ([6.0], 0), ([1], 0), (DUM_, 0), (DUM_, 0), (NEXT, 0), (IERR_, 0))
    if not comp((IERR_, 0), ([-2], 0), _LOUT, _KPRINT):
        NERR = NERR + 1
    if KPRINT >= 3:
        _io.write(LOUT, "/' THIS CALL SHOULD RETURN IERR =',I3", [-1])
    chfdv(([0.0], 0), ([1.0], 0), ([3.0], 0), ([7.0], 0), ([3.0], 0), ([6.0], 0), ([0], 0), (DUM_, 0), (DUM_, 0), (DUM_, 0), (NEXT, 0), (IERR_, 0))
    if not comp((IERR_, 0), ([-1], 0), _LOUT, _KPRINT):
        NERR = NERR + 1
    if KPRINT >= 3:
        _io.write(LOUT, "/' THIS CALL SHOULD RETURN IERR =',I3", [-2])
    chfdv(([1.0], 0), ([1.0], 0), ([3.0], 0), ([7.0], 0), ([3.0], 0), ([6.0], 0), ([1], 0), (DUM_, 0), (DUM_, 0), (DUM_, 0), (NEXT, 0), (IERR_, 0))
    if not comp((IERR_, 0), ([-2], 0), _LOUT, _KPRINT):
        NERR = NERR + 1
    for I in range(1, 11):
        X[I-1] = float(I)
        F[I-1] = float(I + 2)
        D[I-1] = 1.0
    TEMP = X[3]
    X[3] = X[6]
    X[6] = TEMP
    if KPRINT >= 3:
        _io.write(LOUT, "/' THIS CALL SHOULD RETURN IERR =',I3", [-1])
    SKIP_[0] = False
    pchfe(([1], 0), (X, 0), (F, 0), (D, 0), ([1], 0), (SKIP_, 0), ([0], 0), (DUM_, 0), (DUM_, 0), (IERR_, 0))
    if not comp((IERR_, 0), ([-1], 0), _LOUT, _KPRINT):
        NERR = NERR + 1
    if KPRINT >= 3:
        _io.write(LOUT, "/' THIS CALL SHOULD RETURN IERR =',I3", [-3])
    SKIP_[0] = False
    pchfe(([10], 0), (X, 0), (F, 0), (D, 0), ([1], 0), (SKIP_, 0), ([0], 0), (DUM_, 0), (DUM_, 0), (IERR_, 0))
    if not comp((IERR_, 0), ([-3], 0), _LOUT, _KPRINT):
        NERR = NERR + 1
    if KPRINT >= 3:
        _io.write(LOUT, "/' THIS CALL SHOULD RETURN IERR =',I3", [-4])
    SKIP_[0] = True
    pchfe(([10], 0), (X, 0), (F, 0), (D, 0), ([1], 0), (SKIP_, 0), ([0], 0), (DUM_, 0), (DUM_, 0), (IERR_, 0))
    if not comp((IERR_, 0), ([-4], 0), _LOUT, _KPRINT):
        NERR = NERR + 1
    if KPRINT >= 3:
        _io.write(LOUT, "/' THIS CALL SHOULD RETURN IERR =',I3", [-1])
    SKIP_[0] = False
    pchfd(([1], 0), (X, 0), (F, 0), (D, 0), ([1], 0), (SKIP_, 0), ([0], 0), (DUM_, 0), (DUM_, 0), (DUM_, 0), (IERR_, 0))
    if not comp((IERR_, 0), ([-1], 0), _LOUT, _KPRINT):
        NERR = NERR + 1
    if KPRINT >= 3:
        _io.write(LOUT, "/' THIS CALL SHOULD RETURN IERR =',I3", [-3])
    SKIP_[0] = False
    pchfd(([10], 0), (X, 0), (F, 0), (D, 0), ([1], 0), (SKIP_, 0), ([0], 0), (DUM_, 0), (DUM_, 0), (DUM_, 0), (IERR_, 0))
    if not comp((IERR_, 0), ([-3], 0), _LOUT, _KPRINT):
        NERR = NERR + 1
    if KPRINT >= 3:
        _io.write(LOUT, "/' THIS CALL SHOULD RETURN IERR =',I3", [-4])
    SKIP_[0] = True
    pchfd(([10], 0), (X, 0), (F, 0), (D, 0), ([1], 0), (SKIP_, 0), ([0], 0), (DUM_, 0), (DUM_, 0), (DUM_, 0), (IERR_, 0))
    if not comp((IERR_, 0), ([-4], 0), _LOUT, _KPRINT):
        NERR = NERR + 1
    if KPRINT > 2:
        xerdmp()
    if NERR == 0:
        FAIL_[oFAIL] = False
        if KPRINT >= 2:
            _io.write(LOUT, "/' ALL ERROR RETURNS OK.'", [])
    else:
        FAIL_[oFAIL] = True
        if KPRINT >= 2:
            _io.write(LOUT, "//' ***** TROUBLE IN EVERCK *****'                                //5X,I5,' TESTS FAILED TO GIVE EXPECTED RESULTS.'", [NERR])
    xsetf((KONTRL_, 0))
    return
