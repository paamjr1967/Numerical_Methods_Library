from .._rt import _idiv, _io, _pad, _scmp
from ..routines.chbmv import chbmv
from ..routines.chemv import chemv
from ..routines.chpmv import chpmv
from .cmake2 import cmake2
from .cmvch import cmvch
from .lce import lce
from .lceres import lceres
from ..routines.numxer import numxer

ICH = 'UL'

def cchk22(_SNAME, _EPS, _THRESH, _NOUT, _KPRINT, _FATAL, _NIDIM, _IDIM, _NKB, _KB, _NALF, _ALF, _NBET, _BET, _NINC, _INC, _NMAX, _INCMAX, _A, _AA, _AS, _X, _XX, _XS, _Y, _YY, _YS, _YT, _G):
    """Quick check for CHEMV, CHBMV, CHPMV."""
    SNAME = _SNAME[0][_SNAME[1]]
    EPS = _EPS[0][_EPS[1]]
    THRESH = _THRESH[0][_THRESH[1]]
    NOUT = _NOUT[0][_NOUT[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    FATAL_, oFATAL = _FATAL
    NIDIM = _NIDIM[0][_NIDIM[1]]
    NKB = _NKB[0][_NKB[1]]
    NALF = _NALF[0][_NALF[1]]
    NBET = _NBET[0][_NBET[1]]
    NINC = _NINC[0][_NINC[1]]
    NMAX = _NMAX[0][_NMAX[1]]
    INCMAX = _INCMAX[0][_INCMAX[1]]
    ERR_ = [0.0]
    NERR_ = [0]
    FTL_ = [False]
    RESET_ = [False]
    ALPHA = ALS = BETA = BLS = TRANSL = complex(0.0, 0.0)
    ERRMAX = 0.0
    I = IA = IB = IC = IK = IN = INCX = INCXS = INCY = INCYS = IX = IY = 0
    K = KS = LAA = LDA = LDAS = LX = LY = N = NARGS = NC = NK = NS = 0
    BANDED = FULL = NULL = PACKED = False
    UPLO = UPLOS = ' '
    IDIM_, oIDIM_ = _IDIM
    oIDIM = oIDIM_ - 1
    KB_, oKB_ = _KB
    oKB = oKB_ - 1
    ALF_, oALF_ = _ALF
    oALF = oALF_ - 1
    BET_, oBET_ = _BET
    oBET = oBET_ - 1
    INC_, oINC_ = _INC
    oINC = oINC_ - 1
    A_, oA_ = _A
    s1A = NMAX
    oA = oA_ - s1A - 1
    AA_, oAA_ = _AA
    oAA = oAA_ - 1
    AS_, oAS_ = _AS
    oAS = oAS_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    XX_, oXX_ = _XX
    oXX = oXX_ - 1
    XS_, oXS_ = _XS
    oXS = oXS_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    YY_, oYY_ = _YY
    oYY = oYY_ - 1
    YS_, oYS_ = _YS
    oYS = oYS_ - 1
    YT_, oYT_ = _YT
    oYT = oYT_ - 1
    G_, oG_ = _G
    oG = oG_ - 1
    ISAME = [False]*313
    FULL = _scmp(SNAME[2:3], 'E') == 0
    BANDED = _scmp(SNAME[2:3], 'B') == 0
    PACKED = _scmp(SNAME[2:3], 'P') == 0
    if FULL:
        NARGS = 10
    elif BANDED:
        NARGS = 11
    elif PACKED:
        NARGS = 9
    NC = 0
    RESET_[0] = True
    ERRMAX = 0.0
    for IN in range(1, NIDIM + 1):
        N = IDIM_[oIDIM+IN]
        if BANDED:
            NK = NKB
        else:
            NK = 1
        for IK in range(1, NK + 1):
            if BANDED:
                K = KB_[oKB+IK]
            else:
                K = N - 1
            if BANDED:
                LDA = K + 1
            else:
                LDA = N
            if LDA < NMAX:
                LDA = LDA + 1
            if not LDA > NMAX:
                if PACKED:
                    LAA = _idiv(N*(N + 1), 2)
                else:
                    LAA = LDA*N
                NULL = N <= 0
                for IC in range(1, 3):
                    UPLO = _pad(ICH[IC - 1:IC], 1)
                    TRANSL = complex(0.0, 0.0)
                    cmake2(([SNAME[1:3]], 0), ([UPLO], 0), ([' '], 0), ([N], 0), ([N], 0), _A, _NMAX, _AA, ([LDA], 0), ([K], 0), ([K], 0), (RESET_, 0), ([TRANSL], 0))
                    for IX in range(1, NINC + 1):
                        INCX = INC_[oINC+IX]
                        LX = abs(INCX)*N
                        TRANSL = complex(0.5, 0.0)
                        cmake2((['GE'], 0), ([' '], 0), ([' '], 0), ([1], 0), ([N], 0), _X, ([1], 0), _XX, ([abs(INCX)], 0), ([0], 0), ([N - 1], 0), (RESET_, 0), ([TRANSL], 0))
                        if N > 1:
                            X_[oX+_idiv(N, 2)] = complex(0.0, 0.0)
                            XX_[oXX+1 + abs(INCX)*(_idiv(N, 2) - 1)] = complex(0.0, 0.0)
                        for IY in range(1, NINC + 1):
                            INCY = INC_[oINC+IY]
                            LY = abs(INCY)*N
                            for IA in range(1, NALF + 1):
                                ALPHA = ALF_[oALF+IA]
                                for IB in range(1, NBET + 1):
                                    BETA = BET_[oBET+IB]
                                    TRANSL = complex(0.0, 0.0)
                                    cmake2((['GE'], 0), ([' '], 0), ([' '], 0), ([1], 0), ([N], 0), _Y, ([1], 0), _YY, ([abs(INCY)], 0), ([0], 0), ([N - 1], 0), (RESET_, 0), ([TRANSL], 0))
                                    NC = NC + 1
                                    UPLOS = _pad(UPLO, 1)
                                    NS = N
                                    KS = K
                                    ALS = ALPHA
                                    for I in range(1, LAA + 1):
                                        AS_[oAS+I] = AA_[oAA+I]
                                    LDAS = LDA
                                    for I in range(1, LX + 1):
                                        XS_[oXS+I] = XX_[oXX+I]
                                    INCXS = INCX
                                    BLS = BETA
                                    for I in range(1, LY + 1):
                                        YS_[oYS+I] = YY_[oYY+I]
                                    INCYS = INCY
                                    if FULL:
                                        chemv(([UPLO], 0), ([N], 0), ([ALPHA], 0), _AA, ([LDA], 0), _XX, ([INCX], 0), ([BETA], 0), _YY, ([INCY], 0))
                                    elif BANDED:
                                        chbmv(([UPLO], 0), ([N], 0), ([K], 0), ([ALPHA], 0), _AA, ([LDA], 0), _XX, ([INCX], 0), ([BETA], 0), _YY, ([INCY], 0))
                                    elif PACKED:
                                        chpmv(([UPLO], 0), ([N], 0), ([ALPHA], 0), _AA, _XX, ([INCX], 0), ([BETA], 0), _YY, ([INCY], 0))
                                    if numxer((NERR_, 0)) != 0:
                                        if KPRINT >= 2:
                                            _io.write(NOUT, "' ******* FATAL ERROR - ERROR-EXIT TAKEN ON VALID CALL *',      '******'", [])
                                        FATAL_[oFATAL] = True
                                    ISAME[0] = _scmp(UPLO, UPLOS) == 0
                                    ISAME[1] = NS == N
                                    if FULL:
                                        ISAME[2] = ALS == ALPHA
                                        ISAME[3] = lce(_AS, _AA, ([LAA], 0))
                                        ISAME[4] = LDAS == LDA
                                        ISAME[5] = lce(_XS, _XX, ([LX], 0))
                                        ISAME[6] = INCXS == INCX
                                        ISAME[7] = BLS == BETA
                                        if NULL:
                                            ISAME[8] = lce(_YS, _YY, ([LY], 0))
                                        else:
                                            ISAME[8] = lceres((['GE'], 0), ([' '], 0), ([1], 0), ([N], 0), _YS, _YY, ([abs(INCY)], 0))
                                        ISAME[9] = INCYS == INCY
                                    elif BANDED:
                                        ISAME[2] = KS == K
                                        ISAME[3] = ALS == ALPHA
                                        ISAME[4] = lce(_AS, _AA, ([LAA], 0))
                                        ISAME[5] = LDAS == LDA
                                        ISAME[6] = lce(_XS, _XX, ([LX], 0))
                                        ISAME[7] = INCXS == INCX
                                        ISAME[8] = BLS == BETA
                                        if NULL:
                                            ISAME[9] = lce(_YS, _YY, ([LY], 0))
                                        else:
                                            ISAME[9] = lceres((['GE'], 0), ([' '], 0), ([1], 0), ([N], 0), _YS, _YY, ([abs(INCY)], 0))
                                        ISAME[10] = INCYS == INCY
                                    elif PACKED:
                                        ISAME[2] = ALS == ALPHA
                                        ISAME[3] = lce(_AS, _AA, ([LAA], 0))
                                        ISAME[4] = lce(_XS, _XX, ([LX], 0))
                                        ISAME[5] = INCXS == INCX
                                        ISAME[6] = BLS == BETA
                                        if NULL:
                                            ISAME[7] = lce(_YS, _YY, ([LY], 0))
                                        else:
                                            ISAME[7] = lceres((['GE'], 0), ([' '], 0), ([1], 0), ([N], 0), _YS, _YY, ([abs(INCY)], 0))
                                        ISAME[8] = INCYS == INCY
                                    for I in range(1, NARGS + 1):
                                        if not ISAME[I-1]:
                                            FATAL_[oFATAL] = True
                                            if KPRINT >= 2:
                                                _io.write(NOUT, "' ******* FATAL ERROR - PARAMETER NUMBER ', I2, ' WAS CH',      'ANGED INCORRECTLY *******'", [I])
                                    FTL_[0] = False
                                    if not NULL:
                                        cmvch((['N'], 0), ([N], 0), ([N], 0), ([ALPHA], 0), _A, _NMAX, _X, ([INCX], 0), ([BETA], 0), _Y, ([INCY], 0), _YT, _G, _YY, _EPS, (ERR_, 0), (FTL_, 0), _NOUT, ([True], 0), _KPRINT)
                                        ERRMAX = max(ERRMAX, ERR_[0])
                                    if FTL_[0]:
                                        FATAL_[oFATAL] = True
                                        if KPRINT >= 3:
                                            _io.write(NOUT, "' ******* ', A6, ' FAILED ON CALL NUMBER:'", [SNAME])
                                            if FULL:
                                                _io.write(NOUT, "1X, I6, ': ', A6, '(''', A1, ''',', 2( I3, ',' ), '(',          F4.1, ',', F4.1, '), A,', I3, ', X,', I2, ',(', F4.1, ',',        F4.1, '), Y,', I2, ')         .'", [NC, SNAME, UPLO, N, ALPHA, LDA, INCX, BETA, INCY])
                                            elif BANDED:
                                                _io.write(NOUT, "1X, I6, ': ', A6, '(''', A1, ''',', I3, ',(', F4.1, ',',        F4.1, '), AP, X,', I2, ',(', F4.1, ',', F4.1, '), Y,', I2,        ')                .'", [NC, SNAME, UPLO, N, ALPHA, LDA, INCX, BETA, INCY])
                                            elif PACKED:
                                                _io.write(NOUT, "1X, I6, ': ', A6, '(''', A1, ''',', I3, ',(', F4.1, ',',        F4.1, '), AP, X,', I2, ',(', F4.1, ',', F4.1, '), Y,', I2,        ')                .'", [NC, SNAME, UPLO, N, ALPHA, INCX, BETA, INCY])
    if not FATAL_[oFATAL]:
        if KPRINT >= 3:
            if ERRMAX < THRESH:
                _io.write(NOUT, "' ', A6, ' PASSED THE COMPUTATIONAL TESTS (', I6, ' CALL',      'S)'", [SNAME, NC])
            else:
                _io.write(NOUT, "' ', A6, ' COMPLETED THE COMPUTATIONAL TESTS (', I6, ' C',      'ALLS)', /' ******* BUT WITH MAXIMUM TEST RATIO', F8.2,           ' - SUSPECT *******'", [SNAME, NC, ERRMAX])
    return
