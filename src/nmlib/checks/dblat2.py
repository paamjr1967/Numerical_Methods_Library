from .._rt import _idiv, _io, _pad
from .dchk12 import dchk12
from .dchk22 import dchk22
from .dchk32 import dchk32
from .dchk42 import dchk42
from .dchk52 import dchk52
from .dchk62 import dchk62
from .dchke2 import dchke2
from .dmvch import dmvch
from .lde import lde
from ..routines.r1mach import r1mach
from ..routines.xerclr import xerclr

ALF = [0.0, 1.0, 0.7]
BET = [0.0, 1.0, 0.9]
IDIM = [0, 1, 2, 3, 5, 9]
INC = [1, 2, -1, -2]
KB = [0, 1, 2, 4]
SNAMES = ['DGEMV ', 'DGBMV ', 'DSYMV ', 'DSBMV ', 'DSPMV ', 'DTRMV ', 'DTBMV ', 'DTPMV ', 'DTRSV ', 'DTBSV ', 
    'DTPSV ', 'DGER  ', 'DSYR  ', 'DSPR  ', 'DSYR2 ', 'DSPR2 ']

def dblat2(_NOUT, _KPRINT, _IPASS):
    """Driver for testing Level 2 BLAS double precision subroutines."""
    NOUT = _NOUT[0][_NOUT[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    ERR_ = [0.0]
    FTL_ = [False]
    FTL1_ = [False]
    FTL2_ = [False]
    EPS = THRESH = 0.0
    I = ISNUM = J = N = 0
    SAME = TSTERR = False
    TRANS = ' '
    A = [0.0]*4525
    AA = [0.0]*4525
    AS = [0.0]*4525
    G = [0.0]*365
    X = [0.0]*365
    XS = [0.0]*430
    XX = [0.0]*430
    Y = [0.0]*365
    YS = [0.0]*430
    YT = [0.0]*365
    YY = [0.0]*430
    Z = [0.0]*430
    LTEST = [False]*316
    TSTERR = True
    THRESH = 16.0
    IPASS_[oIPASS] = 1
    if KPRINT >= 3:
        _io.write(NOUT, "' TESTS OF THE DOUBLE PRECISION LEVEL 2 BLAS', //' THE F',      'OLLOWING PARAMETER VALUES WILL BE USED:'", [])
        _io.write(NOUT, "'   FOR N              ', 9I6", [*[_x for I_i in range(1, 6 + 1) for _x in [IDIM[I_i-1]]]])
        _io.write(NOUT, "'   FOR K              ', 7I6", [*[_x for I_i in range(1, 4 + 1) for _x in [KB[I_i-1]]]])
        _io.write(NOUT, "'   FOR INCX AND INCY  ', 7I6", [*[_x for I_i in range(1, 4 + 1) for _x in [INC[I_i-1]]]])
        _io.write(NOUT, "'   FOR ALPHA          ', 7F6.1", [*[_x for I_i in range(1, 3 + 1) for _x in [ALF[I_i-1]]]])
        _io.write(NOUT, "'   FOR BETA           ', 7F6.1", [*[_x for I_i in range(1, 3 + 1) for _x in [BET[I_i-1]]]])
        if not TSTERR:
            _io.write(NOUT, "' ERROR-EXITS WILL NOT BE TESTED'", [])
        _io.write(NOUT, "' ROUTINES PASS COMPUTATIONAL TESTS IF TEST RATIO IS LES',      'S THAN', F8.2", [THRESH])
    for I in range(1, 17):
        LTEST[I-1] = True
    EPS = r1mach(([4], 0))
    N = min(32, 65)
    for J in range(1, N + 1):
        for I in range(1, N + 1):
            A[I+J*65-66] = float(max(I - J + 1, 0))
        X[J-1] = float(J)
        Y[J-1] = 0.0
    for J in range(1, N + 1):
        YY[J-1] = float(_idiv(J*((J + 1)*J), 2) - _idiv((J + 1)*J*(J - 1), 3))
    TRANS = _pad('N', 1)
    FTL_[0] = False
    dmvch(([TRANS], 0), ([N], 0), ([N], 0), ([1.0], 0), (A, 0), ([65], 0), (X, 0), ([1], 0), ([0.0], 0), (Y, 0), ([1], 0), (YT, 0), (G, 0), (YY, 0), ([EPS], 0), (ERR_, 0), (FTL_, 0), _NOUT, ([True], 0), _KPRINT)
    SAME = lde((YY, 0), (YT, 0), ([N], 0))
    if not SAME or ERR_[0] != 0.0:
        IPASS_[oIPASS] = 0
        if KPRINT >= 2:
            _io.write(NOUT, "' ERROR IN DMVCH -  IN-LINE DOT PRODUCTS ARE BEING EVALU',      'ATED WRONGLY.', /' DMVCH WAS CALLED WITH TRANS = ', A1,          ' AND RETURNED SAME = ', L1, ' AND ERR = ', F12.3, '.', /         ' THIS MAY BE DUE TO FAULTS IN THE ARITHMETIC OR THE',            ' COMPILER.'", [TRANS, SAME, ERR_[0]])
    TRANS = _pad('T', 1)
    FTL_[0] = False
    dmvch(([TRANS], 0), ([N], 0), ([N], 0), ([1.0], 0), (A, 0), ([65], 0), (X, 0), ([-1], 0), ([0.0], 0), (Y, 0), ([-1], 0), (YT, 0), (G, 0), (YY, 0), ([EPS], 0), (ERR_, 0), (FTL_, 0), _NOUT, ([True], 0), _KPRINT)
    SAME = lde((YY, 0), (YT, 0), ([N], 0))
    if not SAME or ERR_[0] != 0.0:
        IPASS_[oIPASS] = 0
        if KPRINT >= 2:
            _io.write(NOUT, "' ERROR IN DMVCH -  IN-LINE DOT PRODUCTS ARE BEING EVALU',      'ATED WRONGLY.', /' DMVCH WAS CALLED WITH TRANS = ', A1,          ' AND RETURNED SAME = ', L1, ' AND ERR = ', F12.3, '.', /         ' THIS MAY BE DUE TO FAULTS IN THE ARITHMETIC OR THE',            ' COMPILER.'", [TRANS, SAME, ERR_[0]])
    for ISNUM in range(1, 17):
        if not LTEST[ISNUM-1]:
            _io.write(NOUT, "1X, A6, ' WAS NOT TESTED'", [SNAMES[ISNUM-1]])
        else:
            _p1 = 0
            while True:
                if _p1 == 0:
                    FTL1_[0] = False
                    if TSTERR:
                        dchke2(([ISNUM], 0), (SNAMES, ISNUM-1), _NOUT, _KPRINT, (FTL1_, 0))
                    xerclr()
                    FTL2_[0] = False
                    _t2 = ISNUM
                    if _t2 == 1:
                        _p1 = 140
                        continue
                    if _t2 == 2:
                        _p1 = 140
                        continue
                    if _t2 == 3:
                        _p1 = 150
                        continue
                    if _t2 == 4:
                        _p1 = 150
                        continue
                    if _t2 == 5:
                        _p1 = 150
                        continue
                    if _t2 == 6:
                        _p1 = 160
                        continue
                    if _t2 == 7:
                        _p1 = 160
                        continue
                    if _t2 == 8:
                        _p1 = 160
                        continue
                    if _t2 == 9:
                        _p1 = 160
                        continue
                    if _t2 == 10:
                        _p1 = 160
                        continue
                    if _t2 == 11:
                        _p1 = 160
                        continue
                    if _t2 == 12:
                        _p1 = 170
                        continue
                    if _t2 == 13:
                        _p1 = 180
                        continue
                    if _t2 == 14:
                        _p1 = 180
                        continue
                    if _t2 == 15:
                        _p1 = 190
                        continue
                    if _t2 == 16:
                        _p1 = 190
                        continue
                    _p1 = 140
                if _p1 == 140:
                    dchk12((SNAMES, ISNUM-1), ([EPS], 0), ([THRESH], 0), _NOUT, _KPRINT, (FTL2_, 0), ([6], 0), (IDIM, 0), ([4], 0), (KB, 0), ([3], 0), (ALF, 0), ([3], 0), (BET, 0), ([4], 0), (INC, 0), ([65], 0), ([2], 0), (A, 0), (AA, 0), (AS, 0), (X, 0), (XX, 0), (XS, 0), (Y, 0), (YY, 0), (YS, 0), (YT, 0), (G, 0))
                    _p1 = 200
                    continue
                if _p1 == 150:
                    dchk22((SNAMES, ISNUM-1), ([EPS], 0), ([THRESH], 0), _NOUT, _KPRINT, (FTL2_, 0), ([6], 0), (IDIM, 0), ([4], 0), (KB, 0), ([3], 0), (ALF, 0), ([3], 0), (BET, 0), ([4], 0), (INC, 0), ([65], 0), ([2], 0), (A, 0), (AA, 0), (AS, 0), (X, 0), (XX, 0), (XS, 0), (Y, 0), (YY, 0), (YS, 0), (YT, 0), (G, 0))
                    _p1 = 200
                    continue
                if _p1 == 160:
                    dchk32((SNAMES, ISNUM-1), ([EPS], 0), ([THRESH], 0), _NOUT, _KPRINT, (FTL2_, 0), ([6], 0), (IDIM, 0), ([4], 0), (KB, 0), ([4], 0), (INC, 0), ([65], 0), ([2], 0), (A, 0), (AA, 0), (AS, 0), (Y, 0), (YY, 0), (YS, 0), (YT, 0), (G, 0), (Z, 0))
                    _p1 = 200
                    continue
                if _p1 == 170:
                    dchk42((SNAMES, ISNUM-1), ([EPS], 0), ([THRESH], 0), _NOUT, _KPRINT, (FTL2_, 0), ([6], 0), (IDIM, 0), ([3], 0), (ALF, 0), ([4], 0), (INC, 0), ([65], 0), ([2], 0), (A, 0), (AA, 0), (AS, 0), (X, 0), (XX, 0), (XS, 0), (Y, 0), (YY, 0), (YS, 0), (YT, 0), (G, 0), (Z, 0))
                    _p1 = 200
                    continue
                if _p1 == 180:
                    dchk52((SNAMES, ISNUM-1), ([EPS], 0), ([THRESH], 0), _NOUT, _KPRINT, (FTL2_, 0), ([6], 0), (IDIM, 0), ([3], 0), (ALF, 0), ([4], 0), (INC, 0), ([65], 0), ([2], 0), (A, 0), (AA, 0), (AS, 0), (X, 0), (XX, 0), (XS, 0), (Y, 0), (YY, 0), (YS, 0), (YT, 0), (G, 0), (Z, 0))
                    _p1 = 200
                    continue
                if _p1 == 190:
                    dchk62((SNAMES, ISNUM-1), ([EPS], 0), ([THRESH], 0), _NOUT, _KPRINT, (FTL2_, 0), ([6], 0), (IDIM, 0), ([3], 0), (ALF, 0), ([4], 0), (INC, 0), ([65], 0), ([2], 0), (A, 0), (AA, 0), (AS, 0), (X, 0), (XX, 0), (XS, 0), (Y, 0), (YY, 0), (YS, 0), (YT, 0), (G, 0), (Z, 0))
                    _p1 = 200
                if _p1 == 200:
                    if FTL1_[0] or FTL2_[0]:
                        IPASS_[oIPASS] = 0
                break
    return
