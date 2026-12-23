from .._rt import _idiv, _io, _pad
from .lse import lse
from ..routines.r1mach import r1mach
from .schk13 import schk13
from .schk23 import schk23
from .schk33 import schk33
from .schk43 import schk43
from .schk53 import schk53
from .schke3 import schke3
from .smmch import smmch
from ..routines.xerclr import xerclr

ALF = [0.0, 1.0, 0.7]
BET = [0.0, 1.0, 1.3]
IDIM = [0, 1, 2, 3, 5, 9]
SNAMES = ['SGEMM ', 'SSYMM ', 'STRMM ', 'STRSM ', 'SSYRK ', 'SSYR2K']

def sblat3(_NOUT, _KPRINT, _IPASS):
    """Driver for testing Level 3 BLAS single precision subroutines."""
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
    TRANSA = TRANSB = ' '
    AB = [0.0]*8750
    AA = [0.0]*4525
    AS = [0.0]*4525
    G = [0.0]*365
    BB = [0.0]*4525
    BS = [0.0]*4525
    C = [0.0]*4525
    CC = [0.0]*4525
    CS = [0.0]*4525
    CT = [0.0]*365
    W = [0.0]*430
    LTEST = [False]*306
    TSTERR = True
    THRESH = 16.0
    IPASS_[oIPASS] = 1
    if KPRINT >= 3:
        _io.write(NOUT, "' TESTS OF THE REAL             LEVEL 3 BLAS', //' THE F',      'OLLOWING PARAMETER VALUES WILL BE USED:'", [])
        _io.write(NOUT, "'   FOR N              ', 9I6", [*[_x for I_i in range(1, 6 + 1) for _x in [IDIM[I_i-1]]]])
        _io.write(NOUT, "'   FOR ALPHA          ', 7F6.1", [*[_x for I_i in range(1, 3 + 1) for _x in [ALF[I_i-1]]]])
        _io.write(NOUT, "'   FOR BETA           ', 7F6.1", [*[_x for I_i in range(1, 3 + 1) for _x in [BET[I_i-1]]]])
        if not TSTERR:
            _io.write(NOUT, "' ERROR-EXITS WILL NOT BE TESTED'", [])
        _io.write(NOUT, "' ROUTINES PASS COMPUTATIONAL TESTS IF TEST RATIO IS LES',      'S THAN', F8.2", [THRESH])
    for I in range(1, 7):
        LTEST[I-1] = True
    EPS = r1mach(([4], 0))
    N = min(32, 65)
    for J in range(1, N + 1):
        for I in range(1, N + 1):
            AB[I+J*65-66] = float(max(I - J + 1, 0))
        AB[J+4224] = float(J)
        AB[(65 + J)*65-65] = float(J)
        C[J-1] = 0.0
    for J in range(1, N + 1):
        CC[J-1] = float(_idiv(J*((J + 1)*J), 2) - _idiv((J + 1)*J*(J - 1), 3))
    TRANSA = _pad('N', 1)
    TRANSB = _pad('N', 1)
    FTL_[0] = False
    smmch(([TRANSA], 0), ([TRANSB], 0), ([N], 0), ([1], 0), ([N], 0), ([1.0], 0), (AB, 0), ([65], 0), (AB, 4225), ([65], 0), ([0.0], 0), (C, 0), ([65], 0), (CT, 0), (G, 0), (CC, 0), ([65], 0), ([EPS], 0), (ERR_, 0), (FTL_, 0), _NOUT, ([True], 0), _KPRINT)
    SAME = lse((CC, 0), (CT, 0), ([N], 0))
    if not SAME or ERR_[0] != 0.0:
        IPASS_[oIPASS] = 0
        if KPRINT >= 2:
            _io.write(NOUT, "' ERROR IN SMMCH -  IN-LINE DOT PRODUCTS ARE BEING EVALU',      'ATED WRONGLY.', /' SMMCH WAS CALLED WITH TRANSA = ', A1,         ' AND TRANSB = ', A1,                                             ' AND RETURNED SAME = ', L1, ' AND ERR = ', F12.3, '.', /         ' THIS MAY BE DUE TO FAULTS IN THE ARITHMETIC OR THE',            ' COMPILER.'", [TRANSA, TRANSB, SAME, ERR_[0]])
    TRANSB = _pad('T', 1)
    FTL_[0] = False
    smmch(([TRANSA], 0), ([TRANSB], 0), ([N], 0), ([1], 0), ([N], 0), ([1.0], 0), (AB, 0), ([65], 0), (AB, 4225), ([65], 0), ([0.0], 0), (C, 0), ([65], 0), (CT, 0), (G, 0), (CC, 0), ([65], 0), ([EPS], 0), (ERR_, 0), (FTL_, 0), _NOUT, ([True], 0), _KPRINT)
    SAME = lse((CC, 0), (CT, 0), ([N], 0))
    if not SAME or ERR_[0] != 0.0:
        IPASS_[oIPASS] = 0
        if KPRINT >= 2:
            _io.write(NOUT, "' ERROR IN SMMCH -  IN-LINE DOT PRODUCTS ARE BEING EVALU',      'ATED WRONGLY.', /' SMMCH WAS CALLED WITH TRANSA = ', A1,         ' AND TRANSB = ', A1,                                             ' AND RETURNED SAME = ', L1, ' AND ERR = ', F12.3, '.', /         ' THIS MAY BE DUE TO FAULTS IN THE ARITHMETIC OR THE',            ' COMPILER.'", [TRANSA, TRANSB, SAME, ERR_[0]])
    for J in range(1, N + 1):
        AB[J+4224] = float(N - J + 1)
        AB[(65 + J)*65-65] = float(N - J + 1)
    for J in range(1, N + 1):
        CC[N - J] = float(_idiv(J*((J + 1)*J), 2) - _idiv((J + 1)*J*(J - 1), 3))
    TRANSA = _pad('T', 1)
    TRANSB = _pad('N', 1)
    FTL_[0] = False
    smmch(([TRANSA], 0), ([TRANSB], 0), ([N], 0), ([1], 0), ([N], 0), ([1.0], 0), (AB, 0), ([65], 0), (AB, 4225), ([65], 0), ([0.0], 0), (C, 0), ([65], 0), (CT, 0), (G, 0), (CC, 0), ([65], 0), ([EPS], 0), (ERR_, 0), (FTL_, 0), _NOUT, ([True], 0), _KPRINT)
    SAME = lse((CC, 0), (CT, 0), ([N], 0))
    if not SAME or ERR_[0] != 0.0:
        IPASS_[oIPASS] = 0
        if KPRINT >= 2:
            _io.write(NOUT, "' ERROR IN SMMCH -  IN-LINE DOT PRODUCTS ARE BEING EVALU',      'ATED WRONGLY.', /' SMMCH WAS CALLED WITH TRANSA = ', A1,         ' AND TRANSB = ', A1,                                             ' AND RETURNED SAME = ', L1, ' AND ERR = ', F12.3, '.', /         ' THIS MAY BE DUE TO FAULTS IN THE ARITHMETIC OR THE',            ' COMPILER.'", [TRANSA, TRANSB, SAME, ERR_[0]])
    TRANSB = _pad('T', 1)
    FTL_[0] = False
    smmch(([TRANSA], 0), ([TRANSB], 0), ([N], 0), ([1], 0), ([N], 0), ([1.0], 0), (AB, 0), ([65], 0), (AB, 4225), ([65], 0), ([0.0], 0), (C, 0), ([65], 0), (CT, 0), (G, 0), (CC, 0), ([65], 0), ([EPS], 0), (ERR_, 0), (FTL_, 0), _NOUT, ([True], 0), _KPRINT)
    SAME = lse((CC, 0), (CT, 0), ([N], 0))
    if not SAME or ERR_[0] != 0.0:
        IPASS_[oIPASS] = 0
        if KPRINT >= 2:
            _io.write(NOUT, "' ERROR IN SMMCH -  IN-LINE DOT PRODUCTS ARE BEING EVALU',      'ATED WRONGLY.', /' SMMCH WAS CALLED WITH TRANSA = ', A1,         ' AND TRANSB = ', A1,                                             ' AND RETURNED SAME = ', L1, ' AND ERR = ', F12.3, '.', /         ' THIS MAY BE DUE TO FAULTS IN THE ARITHMETIC OR THE',            ' COMPILER.'", [TRANSA, TRANSB, SAME, ERR_[0]])
    for ISNUM in range(1, 7):
        if not LTEST[ISNUM-1]:
            _io.write(NOUT, "1X, A6, ' WAS NOT TESTED'", [SNAMES[ISNUM-1]])
        else:
            _p1 = 0
            while True:
                if _p1 == 0:
                    FTL1_[0] = False
                    if TSTERR:
                        schke3(([ISNUM], 0), (SNAMES, ISNUM-1), _NOUT, _KPRINT, (FTL1_, 0))
                    FTL2_[0] = False
                    xerclr()
                    _t2 = ISNUM
                    if _t2 == 1:
                        _p1 = 140
                        continue
                    if _t2 == 2:
                        _p1 = 150
                        continue
                    if _t2 == 3:
                        _p1 = 160
                        continue
                    if _t2 == 4:
                        _p1 = 160
                        continue
                    if _t2 == 5:
                        _p1 = 170
                        continue
                    if _t2 == 6:
                        _p1 = 180
                        continue
                    _p1 = 140
                if _p1 == 140:
                    schk13((SNAMES, ISNUM-1), ([EPS], 0), ([THRESH], 0), _NOUT, _KPRINT, (FTL2_, 0), ([6], 0), (IDIM, 0), ([3], 0), (ALF, 0), ([3], 0), (BET, 0), ([65], 0), (AB, 0), (AA, 0), (AS, 0), (AB, 4225), (BB, 0), (BS, 0), (C, 0), (CC, 0), (CS, 0), (CT, 0), (G, 0))
                    _p1 = 200
                    continue
                if _p1 == 150:
                    schk23((SNAMES, ISNUM-1), ([EPS], 0), ([THRESH], 0), _NOUT, _KPRINT, (FTL2_, 0), ([6], 0), (IDIM, 0), ([3], 0), (ALF, 0), ([3], 0), (BET, 0), ([65], 0), (AB, 0), (AA, 0), (AS, 0), (AB, 4225), (BB, 0), (BS, 0), (C, 0), (CC, 0), (CS, 0), (CT, 0), (G, 0))
                    _p1 = 200
                    continue
                if _p1 == 160:
                    schk33((SNAMES, ISNUM-1), ([EPS], 0), ([THRESH], 0), _NOUT, _KPRINT, (FTL2_, 0), ([6], 0), (IDIM, 0), ([3], 0), (ALF, 0), ([65], 0), (AB, 0), (AA, 0), (AS, 0), (AB, 4225), (BB, 0), (BS, 0), (CT, 0), (G, 0), (C, 0))
                    _p1 = 200
                    continue
                if _p1 == 170:
                    schk43((SNAMES, ISNUM-1), ([EPS], 0), ([THRESH], 0), _NOUT, _KPRINT, (FTL2_, 0), ([6], 0), (IDIM, 0), ([3], 0), (ALF, 0), ([3], 0), (BET, 0), ([65], 0), (AB, 0), (AA, 0), (AS, 0), (AB, 4225), (BB, 0), (BS, 0), (C, 0), (CC, 0), (CS, 0), (CT, 0), (G, 0))
                    _p1 = 200
                    continue
                if _p1 == 180:
                    schk53((SNAMES, ISNUM-1), ([EPS], 0), ([THRESH], 0), _NOUT, _KPRINT, (FTL2_, 0), ([6], 0), (IDIM, 0), ([3], 0), (ALF, 0), ([3], 0), (BET, 0), ([65], 0), (AB, 0), (AA, 0), (AS, 0), (BB, 0), (BS, 0), (C, 0), (CC, 0), (CS, 0), (CT, 0), (G, 0), (W, 0))
                    _p1 = 200
                if _p1 == 200:
                    if FTL1_[0] or FTL2_[0]:
                        IPASS_[oIPASS] = 0
                break
    return
