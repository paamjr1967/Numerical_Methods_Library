from .._rt import _io, sqrt
from ..routines.d1mach import d1mach
from ..routines.dcov import dcov
from ..routines.denorm import denorm
from .dfcn1 import dfcn1
from .dfcn2 import dfcn2
from .dfcn3 import dfcn3
from ..routines.dfdjc3 import dfdjc3
from ..routines.dnls1e import dnls1e
from ..routines.numxer import numxer
from .pass_ import pass_
from ..routines.xerclr import xerclr
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

def dnls1q(_LUN, _KPRINT, _IPASS):
    """Quick check for DNLS1E, DNLS1 and DCOV."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IFLAG_ = [0]
    INFO_ = [0]
    KONTRL_ = [0]
    LDFJAC_ = [0]
    M_ = [0]
    N_ = [0]
    NERR_ = [0]
    FNORM = FNORMS = ONE = SIGMA = TEMP1 = TEMP2 = TEMP3 = TOL = TOL2 = ZERO = 0.0
    I = INFOS = IOPT = LWA = NPRINT = 0
    FATAL = False
    FJAC = [0.0]*320
    FJROW = [0.0]*302
    FJTJ = [0.0]*303
    FVEC = [0.0]*310
    WA = [0.0]*340
    X = [0.0]*302
    IW = [0]*302
    if KPRINT >= 2:
        _io.write(LUN, "'1' / ' Test DNLS1E, DNLS1 and DCOV'", [])
    IPASS_[oIPASS] = 1
    INFOS = 1
    FNORMS = 11.151779
    M_[0] = 10
    N_[0] = 2
    LWA = 40
    LDFJAC_[0] = 10
    NPRINT = -1
    IFLAG_[0] = 1
    ZERO = 0.0
    ONE = 1.0
    TOL = max(sqrt(40.0*d1mach(([4], 0))), 1e-12)
    TOL2 = sqrt(TOL)
    IOPT = 2
    X[0] = 0.3
    X[1] = 0.4
    dnls1e(dfcn2, ([IOPT], 0), (M_, 0), (N_, 0), (X, 0), (FVEC, 0), ([TOL], 0), ([NPRINT], 0), (INFO_, 0), (IW, 0), (WA, 0), ([LWA], 0))
    FNORM = denorm((M_, 0), (FVEC, 0))
    if INFO_[0] == INFOS and abs(FNORM - FNORMS)/FNORMS <= TOL2:
        FATAL = False
        if KPRINT >= 3:
            pass_(_LUN, ([1], 0), ([1], 0))
    else:
        IPASS_[oIPASS] = 0
        FATAL = True
        if KPRINT >= 2:
            pass_(_LUN, ([1], 0), ([0], 0))
    if FATAL and KPRINT >= 2 or KPRINT >= 3:
        _io.write(LUN, "' EXPECTED VALUE OF INFO AND RESIDUAL NORM', I5, D20.9 /          ' RETURNED VALUE OF INFO AND RESIDUAL NORM', I5, D20.9 /", [INFOS, FNORMS, INFO_[0], FNORM])
    SIGMA = FNORM*FNORM/(M_[0] - N_[0])
    IFLAG_[0] = 2
    dfcn2((IFLAG_, 0), (M_, 0), (N_, 0), (X, 0), (FVEC, 0), (FJAC, 0), (LDFJAC_, 0))
    for I in range(1, 4):
        FJTJ[I-1] = ZERO
    for I in range(1, M_[0] + 1):
        FJTJ[0] = FJTJ[0] + FJAC[I-1]**2
        FJTJ[1] = FJTJ[1] + FJAC[I-1]*FJAC[I+9]
        FJTJ[2] = FJTJ[2] + FJAC[I+9]**2
    dcov(dfcn2, ([IOPT], 0), (M_, 0), (N_, 0), (X, 0), (FVEC, 0), (FJAC, 0), (LDFJAC_, 0), (INFO_, 0), (WA, 0), (WA, N_[0]), (WA, 2*N_[0]), (WA, 3*N_[0]))
    TEMP1 = (FJTJ[0]*FJAC[0] + FJTJ[1]*FJAC[10])/SIGMA
    TEMP2 = (FJTJ[0]*FJAC[10] + FJTJ[1]*FJAC[11])/SIGMA
    TEMP3 = (FJTJ[1]*FJAC[10] + FJTJ[2]*FJAC[11])/SIGMA
    if INFO_[0] == INFOS and abs(TEMP1 - ONE) < TOL2 and abs(TEMP2) < TOL2 and abs(TEMP3 - ONE) < TOL2:
        FATAL = False
        if KPRINT >= 3:
            pass_(_LUN, ([2], 0), ([1], 0))
    else:
        IPASS_[oIPASS] = 0
        FATAL = True
        if KPRINT >= 2:
            pass_(_LUN, ([2], 0), ([0], 0))
    if FATAL and KPRINT >= 2 or KPRINT >= 3:
        _io.write(LUN, "' EXPECTED AND RETURNED VALUE OF INFO', I5, 10X, I5 /             ' RETURNED PRODUCT OF (J-TRANS*J)*COVARIANCE MATRIX/SIGMA'        / ' (SHOULD = THE IDENTITY -- 1.0, 0.0, 1.0)' / 3D20.9 /", [INFOS, INFO_[0], TEMP1, TEMP2, TEMP3])
    IOPT = 1
    X[0] = 0.3
    X[1] = 0.4
    dnls1e(dfcn1, ([IOPT], 0), (M_, 0), (N_, 0), (X, 0), (FVEC, 0), ([TOL], 0), ([NPRINT], 0), (INFO_, 0), (IW, 0), (WA, 0), ([LWA], 0))
    FNORM = denorm((M_, 0), (FVEC, 0))
    if INFO_[0] == INFOS and abs(FNORM - FNORMS)/FNORMS <= TOL2:
        FATAL = False
        if KPRINT >= 3:
            pass_(_LUN, ([3], 0), ([1], 0))
    else:
        IPASS_[oIPASS] = 0
        FATAL = True
        if KPRINT >= 2:
            pass_(_LUN, ([3], 0), ([0], 0))
    if FATAL and KPRINT >= 2 or KPRINT >= 3:
        _io.write(LUN, "' EXPECTED VALUE OF INFO AND RESIDUAL NORM', I5, D20.9 /          ' RETURNED VALUE OF INFO AND RESIDUAL NORM', I5, D20.9 /", [INFOS, FNORMS, INFO_[0], FNORM])
    SIGMA = FNORM*FNORM/(M_[0] - N_[0])
    IFLAG_[0] = 1
    dfdjc3(dfcn1, (M_, 0), (N_, 0), (X, 0), (FVEC, 0), (FJAC, 0), (LDFJAC_, 0), (IFLAG_, 0), ([ZERO], 0), (WA, 0))
    for I in range(1, 4):
        FJTJ[I-1] = ZERO
    for I in range(1, M_[0] + 1):
        FJTJ[0] = FJTJ[0] + FJAC[I-1]**2
        FJTJ[1] = FJTJ[1] + FJAC[I-1]*FJAC[I+9]
        FJTJ[2] = FJTJ[2] + FJAC[I+9]**2
    dcov(dfcn1, ([IOPT], 0), (M_, 0), (N_, 0), (X, 0), (FVEC, 0), (FJAC, 0), (LDFJAC_, 0), (INFO_, 0), (WA, 0), (WA, N_[0]), (WA, 2*N_[0]), (WA, 3*N_[0]))
    TEMP1 = (FJTJ[0]*FJAC[0] + FJTJ[1]*FJAC[10])/SIGMA
    TEMP2 = (FJTJ[0]*FJAC[10] + FJTJ[1]*FJAC[11])/SIGMA
    TEMP3 = (FJTJ[1]*FJAC[10] + FJTJ[2]*FJAC[11])/SIGMA
    if INFO_[0] == INFOS and abs(TEMP1 - ONE) < TOL2 and abs(TEMP2) < TOL2 and abs(TEMP3 - ONE) < TOL2:
        FATAL = False
        if KPRINT >= 3:
            pass_(_LUN, ([4], 0), ([1], 0))
    else:
        IPASS_[oIPASS] = 0
        FATAL = True
        if KPRINT >= 2:
            pass_(_LUN, ([4], 0), ([0], 0))
    if FATAL and KPRINT >= 2 or KPRINT >= 3:
        _io.write(LUN, "' EXPECTED AND RETURNED VALUE OF INFO', I5, 10X, I5 /             ' RETURNED PRODUCT OF (J-TRANS*J)*COVARIANCE MATRIX/SIGMA'        / ' (SHOULD = THE IDENTITY -- 1.0, 0.0, 1.0)' / 3D20.9 /", [INFOS, INFO_[0], TEMP1, TEMP2, TEMP3])
    IOPT = 3
    X[0] = 0.3
    X[1] = 0.4
    dnls1e(dfcn3, ([IOPT], 0), (M_, 0), (N_, 0), (X, 0), (FVEC, 0), ([TOL], 0), ([NPRINT], 0), (INFO_, 0), (IW, 0), (WA, 0), ([LWA], 0))
    FNORM = denorm((M_, 0), (FVEC, 0))
    if INFO_[0] == INFOS and abs(FNORM - FNORMS)/FNORMS <= TOL2:
        FATAL = False
        if KPRINT >= 3:
            pass_(_LUN, ([5], 0), ([1], 0))
    else:
        IPASS_[oIPASS] = 0
        FATAL = True
        if KPRINT >= 2:
            pass_(_LUN, ([5], 0), ([0], 0))
    if FATAL and KPRINT >= 2 or KPRINT >= 3:
        _io.write(LUN, "' EXPECTED VALUE OF INFO AND RESIDUAL NORM', I5, D20.9 /          ' RETURNED VALUE OF INFO AND RESIDUAL NORM', I5, D20.9 /", [INFOS, FNORMS, INFO_[0], FNORM])
    SIGMA = FNORM*FNORM/(M_[0] - N_[0])
    for I in range(1, 4):
        FJTJ[I-1] = ZERO
    IFLAG_[0] = 3
    for I in range(1, M_[0] + 1):
        dfcn3((IFLAG_, 0), (M_, 0), (N_, 0), (X, 0), (FVEC, 0), (FJROW, 0), ([I], 0))
        FJTJ[0] = FJTJ[0] + FJROW[0]**2
        FJTJ[1] = FJTJ[1] + FJROW[0]*FJROW[1]
        FJTJ[2] = FJTJ[2] + FJROW[1]**2
    dcov(dfcn3, ([IOPT], 0), (M_, 0), (N_, 0), (X, 0), (FVEC, 0), (FJAC, 0), (LDFJAC_, 0), (INFO_, 0), (WA, 0), (WA, N_[0]), (WA, 2*N_[0]), (WA, 3*N_[0]))
    TEMP1 = (FJTJ[0]*FJAC[0] + FJTJ[1]*FJAC[10])/SIGMA
    TEMP2 = (FJTJ[0]*FJAC[10] + FJTJ[1]*FJAC[11])/SIGMA
    TEMP3 = (FJTJ[1]*FJAC[10] + FJTJ[2]*FJAC[11])/SIGMA
    if INFO_[0] == INFOS and abs(TEMP1 - ONE) < TOL2 and abs(TEMP2) < TOL2 and abs(TEMP3 - ONE) < TOL2:
        FATAL = False
        if KPRINT >= 3:
            pass_(_LUN, ([6], 0), ([1], 0))
    else:
        IPASS_[oIPASS] = 0
        FATAL = True
        if KPRINT >= 2:
            pass_(_LUN, ([6], 0), ([0], 0))
    if FATAL and KPRINT >= 2 or KPRINT >= 3:
        _io.write(LUN, "' EXPECTED AND RETURNED VALUE OF INFO', I5, 10X, I5 /             ' RETURNED PRODUCT OF (J-TRANS*J)*COVARIANCE MATRIX/SIGMA'        / ' (SHOULD = THE IDENTITY -- 1.0, 0.0, 1.0)' / 3D20.9 /", [INFOS, INFO_[0], TEMP1, TEMP2, TEMP3])
    xgetf((KONTRL_, 0))
    if KPRINT <= 2:
        xsetf(([0], 0))
    else:
        xsetf(([1], 0))
    FATAL = False
    xerclr()
    if KPRINT >= 3:
        _io.write(LUN, "/ ' TRIGGER 2 ERROR MESSAGES',/", [])
    LWA = 35
    IOPT = 2
    X[0] = 0.3
    X[1] = 0.4
    dnls1e(dfcn2, ([IOPT], 0), (M_, 0), (N_, 0), (X, 0), (FVEC, 0), ([TOL], 0), ([NPRINT], 0), (INFO_, 0), (IW, 0), (WA, 0), ([LWA], 0))
    if INFO_[0] != 0 or numxer((NERR_, 0)) != 2:
        FATAL = True
    M_[0] = 0
    dcov(dfcn2, ([IOPT], 0), (M_, 0), (N_, 0), (X, 0), (FVEC, 0), (FJAC, 0), (LDFJAC_, 0), (INFO_, 0), (WA, 0), (WA, N_[0]), (WA, 2*N_[0]), (WA, 3*N_[0]))
    if INFO_[0] != 0 or numxer((NERR_, 0)) != 2:
        FATAL = True
    xsetf((KONTRL_, 0))
    if FATAL:
        IPASS_[oIPASS] = 0
        if KPRINT >= 2:
            _io.write(LUN, "' AT LEAST ONE INCORRECT ARGUMENT TEST FAILED'", [])
    else:
        if KPRINT >= 3:
            _io.write(LUN, "' ALL INCORRECT ARGUMENT TESTS PASSED'", [])
    if IPASS_[oIPASS] == 1 and KPRINT >= 2:
        _io.write(LUN, "/' *************DNLS1E PASSED ALL TESTS*****************'", [])
    if IPASS_[oIPASS] == 0 and KPRINT >= 1:
        _io.write(LUN, "/' ************DNLS1E FAILED SOME TESTS*****************'", [])
    return
