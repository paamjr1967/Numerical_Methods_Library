from .._rt import _idiv, _io, _pad
from .cchk12 import cchk12
from .cchk22 import cchk22
from .cchk32 import cchk32
from .cchk42 import cchk42
from .cchk52 import cchk52
from .cchk62 import cchk62
from .cchke2 import cchke2
from .cmvch import cmvch
from .lce import lce
from ..routines.r1mach import r1mach
from ..routines.xerclr import xerclr

ALF = [complex(0.0, 0.0), complex(1.0, 0.0), complex(0.7, -0.9)]
BET = [complex(0.0, 0.0), complex(1.0, 0.0), complex(1.3, -1.1)]
IDIM = [0, 1, 2, 3, 5, 9]
INC = [1, 2, -1, -2]
KB = [0, 1, 2, 4]
SNAMES = ['CGEMV ', 'CGBMV ', 'CHEMV ', 'CHBMV ', 'CHPMV ', 'CTRMV ', 'CTBMV ', 'CTPMV ', 'CTRSV ', 'CTBSV ', 
    'CTPSV ', 'CGERC ', 'CGERU ', 'CHER  ', 'CHPR  ', 'CHER2 ', 'CHPR2 ']

def cblat2(_NOUT, _KPRINT, _IPASS):
    """Driver for testing Level 2 BLAS complex subroutines."""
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
    A = [complex(0.0, 0.0)]*4525
    AA = [complex(0.0, 0.0)]*4525
    AS = [complex(0.0, 0.0)]*4525
    X = [complex(0.0, 0.0)]*365
    XS = [complex(0.0, 0.0)]*430
    XX = [complex(0.0, 0.0)]*430
    Y = [complex(0.0, 0.0)]*365
    YS = [complex(0.0, 0.0)]*430
    YT = [complex(0.0, 0.0)]*365
    YY = [complex(0.0, 0.0)]*430
    Z = [complex(0.0, 0.0)]*430
    G = [0.0]*365
    LTEST = [False]*317
    TSTERR = True
    THRESH = 16.0
    IPASS_[oIPASS] = 1
    if KPRINT >= 3:
        _io.write(NOUT, "' TESTS OF THE COMPLEX          LEVEL 2 BLAS', //' THE F',      'OLLOWING PARAMETER VALUES WILL BE USED:'", [])
        _io.write(NOUT, "'   FOR N              ', 9I6", [*[_x for I_i in range(1, 6 + 1) for _x in [IDIM[I_i-1]]]])
        _io.write(NOUT, "'   FOR K              ', 7I6", [*[_x for I_i in range(1, 4 + 1) for _x in [KB[I_i-1]]]])
        _io.write(NOUT, "'   FOR INCX AND INCY  ', 7I6", [*[_x for I_i in range(1, 4 + 1) for _x in [INC[I_i-1]]]])
        _io.write(NOUT, "'   FOR ALPHA          ',                                       7( '(', F4.1, ',', F4.1, ')  ', : )", [*[_x for I_i in range(1, 3 + 1) for _x in [ALF[I_i-1]]]])
        _io.write(NOUT, "'   FOR BETA           ',                                       7( '(', F4.1, ',', F4.1, ')  ', : )", [*[_x for I_i in range(1, 3 + 1) for _x in [BET[I_i-1]]]])
        if not TSTERR:
            _io.write(NOUT, "' ERROR-EXITS WILL NOT BE TESTED'", [])
        _io.write(NOUT, "' ROUTINES PASS COMPUTATIONAL TESTS IF TEST RATIO IS LES',      'S THAN', F8.2", [THRESH])
    for I in range(1, 18):
        LTEST[I-1] = True
    EPS = r1mach(([4], 0))
    N = min(32, 65)
    for J in range(1, N + 1):
        for I in range(1, N + 1):
            A[I+J*65-66] = complex(max(I - J + 1, 0))
        X[J-1] = complex(J)
        Y[J-1] = complex(0.0, 0.0)
    for J in range(1, N + 1):
        YY[J-1] = complex(_idiv(J*((J + 1)*J), 2) - _idiv((J + 1)*J*(J - 1), 3))
    TRANS = _pad('N', 1)
    FTL_[0] = False
    cmvch(([TRANS], 0), ([N], 0), ([N], 0), ([complex(1.0, 0.0)], 0), (A, 0), ([65], 0), (X, 0), ([1], 0), ([complex(0.0, 0.0)], 0), (Y, 0), ([1], 0), (YT, 0), (G, 0), (YY, 0), ([EPS], 0), (ERR_, 0), (FTL_, 0), _NOUT, ([True], 0), _KPRINT)
    SAME = lce((YY, 0), (YT, 0), ([N], 0))
    if not SAME or ERR_[0] != 0.0:
        IPASS_[oIPASS] = 0
        if KPRINT >= 2:
            _io.write(NOUT, "' ERROR IN CMVCH -  IN-LINE DOT PRODUCTS ARE BEING EVALU',      'ATED WRONGLY.', /' CMVCH WAS CALLED WITH TRANS = ', A1,          ' AND RETURNED SAME = ', L1, ' AND ERR = ', F12.3, '. ', /     'THIS MAY BE DUE TO FAULTS IN THE ARITHMETIC OR THE COMPILER.'", [TRANS, SAME, ERR_[0]])
    TRANS = _pad('T', 1)
    FTL_[0] = False
    cmvch(([TRANS], 0), ([N], 0), ([N], 0), ([complex(1.0, 0.0)], 0), (A, 0), ([65], 0), (X, 0), ([-1], 0), ([complex(0.0, 0.0)], 0), (Y, 0), ([-1], 0), (YT, 0), (G, 0), (YY, 0), ([EPS], 0), (ERR_, 0), (FTL_, 0), _NOUT, ([True], 0), _KPRINT)
    SAME = lce((YY, 0), (YT, 0), ([N], 0))
    if not SAME or ERR_[0] != 0.0:
        IPASS_[oIPASS] = 0
        if KPRINT >= 2:
            _io.write(NOUT, "' ERROR IN CMVCH -  IN-LINE DOT PRODUCTS ARE BEING EVALU',      'ATED WRONGLY.', /' CMVCH WAS CALLED WITH TRANS = ', A1,          ' AND RETURNED SAME = ', L1, ' AND ERR = ', F12.3, '. ', /     'THIS MAY BE DUE TO FAULTS IN THE ARITHMETIC OR THE COMPILER.'", [TRANS, SAME, ERR_[0]])
    for ISNUM in range(1, 18):
        if not LTEST[ISNUM-1]:
            _io.write(NOUT, "1X, A6, ' WAS NOT TESTED'", [SNAMES[ISNUM-1]])
        else:
            _p1 = 0
            while True:
                if _p1 == 0:
                    FTL1_[0] = False
                    if TSTERR:
                        cchke2(([ISNUM], 0), (SNAMES, ISNUM-1), _NOUT, _KPRINT, (FTL1_, 0))
                    FTL2_[0] = False
                    xerclr()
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
                        _p1 = 170
                        continue
                    if _t2 == 14:
                        _p1 = 180
                        continue
                    if _t2 == 15:
                        _p1 = 180
                        continue
                    if _t2 == 16:
                        _p1 = 190
                        continue
                    if _t2 == 17:
                        _p1 = 190
                        continue
                    _p1 = 140
                if _p1 == 140:
                    cchk12((SNAMES, ISNUM-1), ([EPS], 0), ([THRESH], 0), _NOUT, _KPRINT, (FTL2_, 0), ([6], 0), (IDIM, 0), ([4], 0), (KB, 0), ([3], 0), (ALF, 0), ([3], 0), (BET, 0), ([4], 0), (INC, 0), ([65], 0), ([2], 0), (A, 0), (AA, 0), (AS, 0), (X, 0), (XX, 0), (XS, 0), (Y, 0), (YY, 0), (YS, 0), (YT, 0), (G, 0))
                    _p1 = 200
                    continue
                if _p1 == 150:
                    cchk22((SNAMES, ISNUM-1), ([EPS], 0), ([THRESH], 0), _NOUT, _KPRINT, (FTL2_, 0), ([6], 0), (IDIM, 0), ([4], 0), (KB, 0), ([3], 0), (ALF, 0), ([3], 0), (BET, 0), ([4], 0), (INC, 0), ([65], 0), ([2], 0), (A, 0), (AA, 0), (AS, 0), (X, 0), (XX, 0), (XS, 0), (Y, 0), (YY, 0), (YS, 0), (YT, 0), (G, 0))
                    _p1 = 200
                    continue
                if _p1 == 160:
                    cchk32((SNAMES, ISNUM-1), ([EPS], 0), ([THRESH], 0), _NOUT, _KPRINT, (FTL2_, 0), ([6], 0), (IDIM, 0), ([4], 0), (KB, 0), ([4], 0), (INC, 0), ([65], 0), ([2], 0), (A, 0), (AA, 0), (AS, 0), (Y, 0), (YY, 0), (YS, 0), (YT, 0), (G, 0), (Z, 0))
                    _p1 = 200
                    continue
                if _p1 == 170:
                    cchk42((SNAMES, ISNUM-1), ([EPS], 0), ([THRESH], 0), _NOUT, _KPRINT, (FTL2_, 0), ([6], 0), (IDIM, 0), ([3], 0), (ALF, 0), ([4], 0), (INC, 0), ([65], 0), ([2], 0), (A, 0), (AA, 0), (AS, 0), (X, 0), (XX, 0), (XS, 0), (Y, 0), (YY, 0), (YS, 0), (YT, 0), (G, 0), (Z, 0))
                    _p1 = 200
                    continue
                if _p1 == 180:
                    cchk52((SNAMES, ISNUM-1), ([EPS], 0), ([THRESH], 0), _NOUT, _KPRINT, (FTL2_, 0), ([6], 0), (IDIM, 0), ([3], 0), (ALF, 0), ([4], 0), (INC, 0), ([65], 0), ([2], 0), (A, 0), (AA, 0), (AS, 0), (X, 0), (XX, 0), (XS, 0), (Y, 0), (YY, 0), (YS, 0), (YT, 0), (G, 0), (Z, 0))
                    _p1 = 200
                    continue
                if _p1 == 190:
                    cchk62((SNAMES, ISNUM-1), ([EPS], 0), ([THRESH], 0), _NOUT, _KPRINT, (FTL2_, 0), ([6], 0), (IDIM, 0), ([3], 0), (ALF, 0), ([4], 0), (INC, 0), ([65], 0), ([2], 0), (A, 0), (AA, 0), (AS, 0), (X, 0), (XX, 0), (XS, 0), (Y, 0), (YY, 0), (YS, 0), (YT, 0), (G, 0), (Z, 0))
                    _p1 = 200
                if _p1 == 200:
                    if FTL1_[0] or FTL2_[0]:
                        IPASS_[oIPASS] = 0
                break
    return
