from .._rt import _idiv, _io, _pad, _scmp
from .cmake2 import cmake2
from .cmvch import cmvch
from ..routines.ctbmv import ctbmv
from ..routines.ctbsv import ctbsv
from ..routines.ctpmv import ctpmv
from ..routines.ctpsv import ctpsv
from ..routines.ctrmv import ctrmv
from ..routines.ctrsv import ctrsv
from .lce import lce
from .lceres import lceres
from ..routines.numxer import numxer

ICHD = 'UN'
ICHU = 'UL'
ICHT = 'NTC'

def cchk32(_SNAME, _EPS, _THRESH, _NOUT, _KPRINT, _FATAL, _NIDIM, _IDIM, _NKB, _KB, _NINC, _INC, _NMAX, _INCMAX, _A, _AA, _AS, _X, _XX, _XS, _XT, _G, _Z):
    """Quick check for CTRMV, CTBMV, CTPMV, CTRSV, CTBSV and CTPSV."""
    SNAME = _SNAME[0][_SNAME[1]]
    EPS = _EPS[0][_EPS[1]]
    THRESH = _THRESH[0][_THRESH[1]]
    NOUT = _NOUT[0][_NOUT[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    FATAL_, oFATAL = _FATAL
    NIDIM = _NIDIM[0][_NIDIM[1]]
    NKB = _NKB[0][_NKB[1]]
    NINC = _NINC[0][_NINC[1]]
    NMAX = _NMAX[0][_NMAX[1]]
    INCMAX = _INCMAX[0][_INCMAX[1]]
    ERR_ = [0.0]
    NERR_ = [0]
    FTL_ = [False]
    RESET_ = [False]
    TRANSL = complex(0.0, 0.0)
    ERRMAX = 0.0
    I = ICD = ICT = ICU = IK = IN = INCX = INCXS = IX = K = KS = LAA = 0
    LDA = LDAS = LX = N = NARGS = NC = NK = NS = 0
    BANDED = FULL = NULL = PACKED = False
    DIAG = DIAGS = TRANS = TRANSS = UPLO = UPLOS = ' '
    IDIM_, oIDIM_ = _IDIM
    oIDIM = oIDIM_ - 1
    KB_, oKB_ = _KB
    oKB = oKB_ - 1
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
    XT_, oXT_ = _XT
    oXT = oXT_ - 1
    G_, oG_ = _G
    oG = oG_ - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    ISAME = [False]*313
    FULL = _scmp(SNAME[2:3], 'R') == 0
    BANDED = _scmp(SNAME[2:3], 'B') == 0
    PACKED = _scmp(SNAME[2:3], 'P') == 0
    if FULL:
        NARGS = 8
    elif BANDED:
        NARGS = 9
    elif PACKED:
        NARGS = 7
    NC = 0
    RESET_[0] = True
    ERRMAX = 0.0
    for I in range(1, NMAX + 1):
        Z_[oZ+I] = complex(0.0, 0.0)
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
                for ICU in range(1, 3):
                    UPLO = _pad(ICHU[ICU - 1:ICU], 1)
                    for ICT in range(1, 4):
                        TRANS = _pad(ICHT[ICT - 1:ICT], 1)
                        for ICD in range(1, 3):
                            DIAG = _pad(ICHD[ICD - 1:ICD], 1)
                            TRANSL = complex(0.0, 0.0)
                            cmake2(([SNAME[1:3]], 0), ([UPLO], 0), ([DIAG], 0), ([N], 0), ([N], 0), _A, _NMAX, _AA, ([LDA], 0), ([K], 0), ([K], 0), (RESET_, 0), ([TRANSL], 0))
                            for IX in range(1, NINC + 1):
                                INCX = INC_[oINC+IX]
                                LX = abs(INCX)*N
                                TRANSL = complex(0.5, 0.0)
                                cmake2((['GE'], 0), ([' '], 0), ([' '], 0), ([1], 0), ([N], 0), _X, ([1], 0), _XX, ([abs(INCX)], 0), ([0], 0), ([N - 1], 0), (RESET_, 0), ([TRANSL], 0))
                                if N > 1:
                                    X_[oX+_idiv(N, 2)] = complex(0.0, 0.0)
                                    XX_[oXX+1 + abs(INCX)*(_idiv(N, 2) - 1)] = complex(0.0, 0.0)
                                NC = NC + 1
                                UPLOS = _pad(UPLO, 1)
                                TRANSS = _pad(TRANS, 1)
                                DIAGS = _pad(DIAG, 1)
                                NS = N
                                KS = K
                                for I in range(1, LAA + 1):
                                    AS_[oAS+I] = AA_[oAA+I]
                                LDAS = LDA
                                for I in range(1, LX + 1):
                                    XS_[oXS+I] = XX_[oXX+I]
                                INCXS = INCX
                                if _scmp(SNAME[3:5], 'MV') == 0:
                                    if FULL:
                                        ctrmv(([UPLO], 0), ([TRANS], 0), ([DIAG], 0), ([N], 0), _AA, ([LDA], 0), _XX, ([INCX], 0))
                                    elif BANDED:
                                        ctbmv(([UPLO], 0), ([TRANS], 0), ([DIAG], 0), ([N], 0), ([K], 0), _AA, ([LDA], 0), _XX, ([INCX], 0))
                                    elif PACKED:
                                        ctpmv(([UPLO], 0), ([TRANS], 0), ([DIAG], 0), ([N], 0), _AA, _XX, ([INCX], 0))
                                elif _scmp(SNAME[3:5], 'SV') == 0:
                                    if FULL:
                                        ctrsv(([UPLO], 0), ([TRANS], 0), ([DIAG], 0), ([N], 0), _AA, ([LDA], 0), _XX, ([INCX], 0))
                                    elif BANDED:
                                        ctbsv(([UPLO], 0), ([TRANS], 0), ([DIAG], 0), ([N], 0), ([K], 0), _AA, ([LDA], 0), _XX, ([INCX], 0))
                                    elif PACKED:
                                        ctpsv(([UPLO], 0), ([TRANS], 0), ([DIAG], 0), ([N], 0), _AA, _XX, ([INCX], 0))
                                if numxer((NERR_, 0)) != 0:
                                    if KPRINT >= 2:
                                        _io.write(NOUT, "' ******* FATAL ERROR - ERROR-EXIT TAKEN ON VALID CALL *',      '******'", [])
                                    FATAL_[oFATAL] = True
                                ISAME[0] = _scmp(UPLO, UPLOS) == 0
                                ISAME[1] = _scmp(TRANS, TRANSS) == 0
                                ISAME[2] = _scmp(DIAG, DIAGS) == 0
                                ISAME[3] = NS == N
                                if FULL:
                                    ISAME[4] = lce(_AS, _AA, ([LAA], 0))
                                    ISAME[5] = LDAS == LDA
                                    if NULL:
                                        ISAME[6] = lce(_XS, _XX, ([LX], 0))
                                    else:
                                        ISAME[6] = lceres((['GE'], 0), ([' '], 0), ([1], 0), ([N], 0), _XS, _XX, ([abs(INCX)], 0))
                                    ISAME[7] = INCXS == INCX
                                elif BANDED:
                                    ISAME[4] = KS == K
                                    ISAME[5] = lce(_AS, _AA, ([LAA], 0))
                                    ISAME[6] = LDAS == LDA
                                    if NULL:
                                        ISAME[7] = lce(_XS, _XX, ([LX], 0))
                                    else:
                                        ISAME[7] = lceres((['GE'], 0), ([' '], 0), ([1], 0), ([N], 0), _XS, _XX, ([abs(INCX)], 0))
                                    ISAME[8] = INCXS == INCX
                                elif PACKED:
                                    ISAME[4] = lce(_AS, _AA, ([LAA], 0))
                                    if NULL:
                                        ISAME[5] = lce(_XS, _XX, ([LX], 0))
                                    else:
                                        ISAME[5] = lceres((['GE'], 0), ([' '], 0), ([1], 0), ([N], 0), _XS, _XX, ([abs(INCX)], 0))
                                    ISAME[6] = INCXS == INCX
                                for I in range(1, NARGS + 1):
                                    if not ISAME[I-1]:
                                        FATAL_[oFATAL] = True
                                        if KPRINT >= 2:
                                            _io.write(NOUT, "' ******* FATAL ERROR - PARAMETER NUMBER ', I2, ' WAS CH',      'ANGED INCORRECTLY *******'", [I])
                                FTL_[0] = False
                                if not NULL:
                                    if _scmp(SNAME[3:5], 'MV') == 0:
                                        cmvch(([TRANS], 0), ([N], 0), ([N], 0), ([complex(1.0, 0.0)], 0), _A, _NMAX, _X, ([INCX], 0), ([complex(0.0, 0.0)], 0), _Z, ([INCX], 0), _XT, _G, _XX, _EPS, (ERR_, 0), (FTL_, 0), _NOUT, ([True], 0), _KPRINT)
                                    elif _scmp(SNAME[3:5], 'SV') == 0:
                                        for I in range(1, N + 1):
                                            Z_[oZ+I] = XX_[oXX+1 + (I - 1)*abs(INCX)]
                                            XX_[oXX+1 + (I - 1)*abs(INCX)] = X_[oX+I]
                                        cmvch(([TRANS], 0), ([N], 0), ([N], 0), ([complex(1.0, 0.0)], 0), _A, _NMAX, _Z, ([INCX], 0), ([complex(0.0, 0.0)], 0), _X, ([INCX], 0), _XT, _G, _XX, _EPS, (ERR_, 0), (FTL_, 0), _NOUT, ([False], 0), _KPRINT)
                                    ERRMAX = max(ERRMAX, ERR_[0])
                                if FTL_[0]:
                                    FATAL_[oFATAL] = True
                                    if KPRINT >= 3:
                                        _io.write(NOUT, "' ******* ', A6, ' FAILED ON CALL NUMBER:'", [SNAME])
                                        if FULL:
                                            _io.write(NOUT, "1X, I6, ': ', A6, '(', 3( '''', A1, ''',' ), 2( I3, ',' ),      ' A,', I3, ', X,', I2, ')                               .'", [NC, SNAME, UPLO, TRANS, DIAG, N, LDA, INCX])
                                        elif BANDED:
                                            _io.write(NOUT, "1X, I6, ': ', A6, '(', 3( '''', A1, ''',' ), I3, ', AP, ',      'X,', I2, ')                                      .'", [NC, SNAME, UPLO, TRANS, DIAG, N, K, LDA, INCX])
                                        elif PACKED:
                                            _io.write(NOUT, "1X, I6, ': ', A6, '(', 3( '''', A1, ''',' ), I3, ', AP, ',      'X,', I2, ')                                      .'", [NC, SNAME, UPLO, TRANS, DIAG, N, INCX])
    if not FATAL_[oFATAL]:
        if KPRINT >= 3:
            if ERRMAX < THRESH:
                _io.write(NOUT, "' ', A6, ' PASSED THE COMPUTATIONAL TESTS (', I6, ' CALL',      'S)'", [SNAME, NC])
            else:
                _io.write(NOUT, "' ', A6, ' COMPLETED THE COMPUTATIONAL TESTS (', I6, ' C',      'ALLS)', /' ******* BUT WITH MAXIMUM TEST RATIO', F8.2,           ' - SUSPECT *******'", [SNAME, NC, ERRMAX])
    return
