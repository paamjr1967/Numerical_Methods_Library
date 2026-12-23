from .._rt import _idiv, _io, _pad, _scmp
from .lse import lse
from .lseres import lseres
from ..routines.numxer import numxer
from .smake2 import smake2
from .smvch import smvch
from ..routines.sspr2 import sspr2
from ..routines.ssyr2 import ssyr2

ICH = 'UL'

def schk62(_SNAME, _EPS, _THRESH, _NOUT, _KPRINT, _FATAL, _NIDIM, _IDIM, _NALF, _ALF, _NINC, _INC, _NMAX, _INCMAX, _A, _AA, _AS, _X, _XX, _XS, _Y, _YY, _YS, _YT, _G, _Z):
    """Quick check for SSYR2 and SSPR2."""
    SNAME = _SNAME[0][_SNAME[1]]
    EPS = _EPS[0][_EPS[1]]
    THRESH = _THRESH[0][_THRESH[1]]
    NOUT = _NOUT[0][_NOUT[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    FATAL_, oFATAL = _FATAL
    NIDIM = _NIDIM[0][_NIDIM[1]]
    NALF = _NALF[0][_NALF[1]]
    NINC = _NINC[0][_NINC[1]]
    NMAX = _NMAX[0][_NMAX[1]]
    INCMAX = _INCMAX[0][_INCMAX[1]]
    ERR_ = [0.0]
    NERR_ = [0]
    FTL_ = [False]
    RESET_ = [False]
    ALPHA = ALS = ERRMAX = TRANSL = 0.0
    I = IA = IC = IN = INCX = INCXS = INCY = INCYS = IX = IY = J = JA = 0
    JJ = LAA = LDA = LDAS = LJ = LX = LY = N = NARGS = NC = NS = 0
    FULL = NULL = PACKED = UPPER = False
    UPLO = UPLOS = ' '
    IDIM_, oIDIM_ = _IDIM
    oIDIM = oIDIM_ - 1
    ALF_, oALF_ = _ALF
    oALF = oALF_ - 1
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
    Z_, oZ_ = _Z
    s1Z = NMAX
    oZ = oZ_ - s1Z - 1
    W = [0.0]*302
    ISAME = [False]*313
    FULL = _scmp(SNAME[2:3], 'Y') == 0
    PACKED = _scmp(SNAME[2:3], 'P') == 0
    if FULL:
        NARGS = 9
    elif PACKED:
        NARGS = 8
    NC = 0
    RESET_[0] = True
    ERRMAX = 0.0
    for IN in range(1, NIDIM + 1):
        N = IDIM_[oIDIM+IN]
        LDA = N
        if LDA < NMAX:
            LDA = LDA + 1
        if not LDA > NMAX:
            if PACKED:
                LAA = _idiv(N*(N + 1), 2)
            else:
                LAA = LDA*N
            for IC in range(1, 3):
                UPLO = _pad(ICH[IC - 1:IC], 1)
                UPPER = _scmp(UPLO, 'U') == 0
                for IX in range(1, NINC + 1):
                    INCX = INC_[oINC+IX]
                    LX = abs(INCX)*N
                    TRANSL = 0.5
                    smake2((['GE'], 0), ([' '], 0), ([' '], 0), ([1], 0), ([N], 0), _X, ([1], 0), _XX, ([abs(INCX)], 0), ([0], 0), ([N - 1], 0), (RESET_, 0), ([TRANSL], 0))
                    if N > 1:
                        X_[oX+_idiv(N, 2)] = 0.0
                        XX_[oXX+1 + abs(INCX)*(_idiv(N, 2) - 1)] = 0.0
                    for IY in range(1, NINC + 1):
                        INCY = INC_[oINC+IY]
                        LY = abs(INCY)*N
                        TRANSL = 0.0
                        smake2((['GE'], 0), ([' '], 0), ([' '], 0), ([1], 0), ([N], 0), _Y, ([1], 0), _YY, ([abs(INCY)], 0), ([0], 0), ([N - 1], 0), (RESET_, 0), ([TRANSL], 0))
                        if N > 1:
                            Y_[oY+_idiv(N, 2)] = 0.0
                            YY_[oYY+1 + abs(INCY)*(_idiv(N, 2) - 1)] = 0.0
                        for IA in range(1, NALF + 1):
                            ALPHA = ALF_[oALF+IA]
                            NULL = N <= 0 or ALPHA == 0.0
                            TRANSL = 0.0
                            smake2(([SNAME[1:3]], 0), ([UPLO], 0), ([' '], 0), ([N], 0), ([N], 0), _A, _NMAX, _AA, ([LDA], 0), ([N - 1], 0), ([N - 1], 0), (RESET_, 0), ([TRANSL], 0))
                            NC = NC + 1
                            UPLOS = _pad(UPLO, 1)
                            NS = N
                            ALS = ALPHA
                            for I in range(1, LAA + 1):
                                AS_[oAS+I] = AA_[oAA+I]
                            LDAS = LDA
                            for I in range(1, LX + 1):
                                XS_[oXS+I] = XX_[oXX+I]
                            INCXS = INCX
                            for I in range(1, LY + 1):
                                YS_[oYS+I] = YY_[oYY+I]
                            INCYS = INCY
                            if FULL:
                                ssyr2(([UPLO], 0), ([N], 0), ([ALPHA], 0), _XX, ([INCX], 0), _YY, ([INCY], 0), _AA, ([LDA], 0))
                            elif PACKED:
                                sspr2(([UPLO], 0), ([N], 0), ([ALPHA], 0), _XX, ([INCX], 0), _YY, ([INCY], 0), _AA)
                            if numxer((NERR_, 0)) != 0:
                                if KPRINT >= 2:
                                    _io.write(NOUT, "' ******* FATAL ERROR - ERROR-EXIT TAKEN ON VALID CALL *',      '******'", [])
                                FATAL_[oFATAL] = True
                            ISAME[0] = _scmp(UPLO, UPLOS) == 0
                            ISAME[1] = NS == N
                            ISAME[2] = ALS == ALPHA
                            ISAME[3] = lse(_XS, _XX, ([LX], 0))
                            ISAME[4] = INCXS == INCX
                            ISAME[5] = lse(_YS, _YY, ([LY], 0))
                            ISAME[6] = INCYS == INCY
                            if NULL:
                                ISAME[7] = lse(_AS, _AA, ([LAA], 0))
                            else:
                                ISAME[7] = lseres(([SNAME[1:3]], 0), ([UPLO], 0), ([N], 0), ([N], 0), _AS, _AA, ([LDA], 0))
                            if not PACKED:
                                ISAME[8] = LDAS == LDA
                            for I in range(1, NARGS + 1):
                                if not ISAME[I-1]:
                                    FATAL_[oFATAL] = True
                                    if KPRINT >= 2:
                                        _io.write(NOUT, "' ******* FATAL ERROR - PARAMETER NUMBER ', I2, ' WAS CH',      'ANGED INCORRECTLY *******'", [I])
                            FTL_[0] = False
                            if not NULL:
                                if INCX > 0:
                                    for I in range(1, N + 1):
                                        Z_[oZ+I+s1Z] = X_[oX+I]
                                else:
                                    for I in range(1, N + 1):
                                        Z_[oZ+I+s1Z] = X_[oX+N - I+1]
                                if INCY > 0:
                                    for I in range(1, N + 1):
                                        Z_[oZ+I+2*s1Z] = Y_[oY+I]
                                else:
                                    for I in range(1, N + 1):
                                        Z_[oZ+I+2*s1Z] = Y_[oY+N - I+1]
                                JA = 1
                                for J in range(1, N + 1):
                                    W[0] = Z_[oZ+J+2*s1Z]
                                    W[1] = Z_[oZ+J+s1Z]
                                    if UPPER:
                                        JJ = 1
                                        LJ = J
                                    else:
                                        JJ = J
                                        LJ = N - J + 1
                                    smvch((['N'], 0), ([LJ], 0), ([2], 0), ([ALPHA], 0), (Z_, oZ+JJ+s1Z), _NMAX, (W, 0), ([1], 0), ([1.0], 0), (A_, oA+JJ+J*s1A), ([1], 0), _YT, _G, (AA_, oAA+JA), _EPS, (ERR_, 0), (FTL_, 0), _NOUT, ([True], 0), _KPRINT)
                                    if FULL:
                                        if UPPER:
                                            JA = JA + LDA
                                        else:
                                            JA = JA + LDA + 1
                                    else:
                                        JA = JA + LJ
                                    ERRMAX = max(ERRMAX, ERR_[0])
                                    if FTL_[0]:
                                        FATAL_[oFATAL] = True
                                        if KPRINT >= 3:
                                            _io.write(NOUT, "'      THESE ARE THE RESULTS FOR COLUMN ', I3", [J])
                                            _io.write(NOUT, "' ******* ', A6, ' FAILED ON CALL NUMBER:'", [SNAME])
                                            if FULL:
                                                _io.write(NOUT, "1X, I6, ': ', A6, '(''', A1, ''',', I3, ',', F4.1, ', X,',      I2, ', Y,', I2, ', A,', I3, ')                  .'", [NC, SNAME, UPLO, N, ALPHA, INCX, INCY, LDA])
                                            elif PACKED:
                                                _io.write(NOUT, "1X, I6, ': ', A6, '(''', A1, ''',', I3, ',', F4.1, ', X,',      I2, ', Y,', I2, ', AP)                     .'", [NC, SNAME, UPLO, N, ALPHA, INCX, INCY])
    if not FATAL_[oFATAL]:
        if KPRINT >= 3:
            if ERRMAX < THRESH:
                _io.write(NOUT, "' ', A6, ' PASSED THE COMPUTATIONAL TESTS (', I6, ' CALL',      'S)'", [SNAME, NC])
            else:
                _io.write(NOUT, "' ', A6, ' COMPLETED THE COMPUTATIONAL TESTS (', I6, ' C',      'ALLS)', /' ******* BUT WITH MAXIMUM TEST RATIO', F8.2,           ' - SUSPECT *******'", [SNAME, NC, ERRMAX])
    return
