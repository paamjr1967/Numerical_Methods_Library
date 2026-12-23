from .._rt import _io, _pad, _scmp
from .cmake3 import cmake3
from .cmmch import cmmch
from ..routines.ctrmm import ctrmm
from ..routines.ctrsm import ctrsm
from .lce import lce
from .lceres import lceres
from ..routines.numxer import numxer

ICHU = 'UL'
ICHS = 'LR'
ICHD = 'UN'
ICHT = 'NTC'

def cchk33(_SNAME, _EPS, _THRESH, _NOUT, _KPRINT, _FATAL, _NIDIM, _IDIM, _NALF, _ALF, _NMAX, _A, _AA, _AS, _B, _BB, _BS, _CT, _G, _C):
    """Quick check for CTRMM and CTRSM."""
    SNAME = _SNAME[0][_SNAME[1]]
    EPS = _EPS[0][_EPS[1]]
    THRESH = _THRESH[0][_THRESH[1]]
    NOUT = _NOUT[0][_NOUT[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    FATAL_, oFATAL = _FATAL
    NIDIM = _NIDIM[0][_NIDIM[1]]
    NALF = _NALF[0][_NALF[1]]
    NMAX = _NMAX[0][_NMAX[1]]
    ERR_ = [0.0]
    NERR_ = [0]
    FTL_ = [False]
    RESET_ = [False]
    ALPHA = ALS = complex(0.0, 0.0)
    ERRMAX = 0.0
    I = IA = ICD = ICS = ICT = ICU = IM = IN = J = LAA = LBB = LDA = 0
    LDAS = LDB = LDBS = M = MS = N = NA = NARGS = NC = NS = 0
    LEFT = NULL = False
    DIAG = DIAGS = SIDE = SIDES = TRANAS = TRANSA = UPLO = UPLOS = ' '
    IDIM_, oIDIM_ = _IDIM
    oIDIM = oIDIM_ - 1
    ALF_, oALF_ = _ALF
    oALF = oALF_ - 1
    A_, oA_ = _A
    s1A = NMAX
    oA = oA_ - s1A - 1
    AA_, oAA_ = _AA
    oAA = oAA_ - 1
    AS_, oAS_ = _AS
    oAS = oAS_ - 1
    B_, oB_ = _B
    s1B = NMAX
    oB = oB_ - s1B - 1
    BB_, oBB_ = _BB
    oBB = oBB_ - 1
    BS_, oBS_ = _BS
    oBS = oBS_ - 1
    CT_, oCT_ = _CT
    oCT = oCT_ - 1
    G_, oG_ = _G
    oG = oG_ - 1
    C_, oC_ = _C
    s1C = NMAX
    oC = oC_ - s1C - 1
    ISAME = [False]*313
    _j = 0
    NARGS = 11
    NC = 0
    RESET_[0] = True
    ERRMAX = 0.0
    for J in range(1, NMAX + 1):
        for I in range(1, NMAX + 1):
            C_[oC+I+J*s1C] = complex(0.0, 0.0)
    for IM in range(1, NIDIM + 1):
        M = IDIM_[oIDIM+IM]
        for IN in range(1, NIDIM + 1):
            N = IDIM_[oIDIM+IN]
            LDB = M
            if LDB < NMAX:
                LDB = LDB + 1
            if not LDB > NMAX:
                LBB = LDB*N
                NULL = M <= 0 or N <= 0
                for ICS in range(1, 3):
                    SIDE = _pad(ICHS[ICS - 1:ICS], 1)
                    LEFT = _scmp(SIDE, 'L') == 0
                    if LEFT:
                        NA = M
                    else:
                        NA = N
                    LDA = NA
                    if LDA < NMAX:
                        LDA = LDA + 1
                    if LDA > NMAX:
                        _j = 130
                        break
                    LAA = LDA*NA
                    for ICU in range(1, 3):
                        UPLO = _pad(ICHU[ICU - 1:ICU], 1)
                        for ICT in range(1, 4):
                            TRANSA = _pad(ICHT[ICT - 1:ICT], 1)
                            for ICD in range(1, 3):
                                DIAG = _pad(ICHD[ICD - 1:ICD], 1)
                                for IA in range(1, NALF + 1):
                                    ALPHA = ALF_[oALF+IA]
                                    cmake3((['TR'], 0), ([UPLO], 0), ([DIAG], 0), ([NA], 0), ([NA], 0), _A, _NMAX, _AA, ([LDA], 0), (RESET_, 0), ([complex(0.0, 0.0)], 0))
                                    cmake3((['GE'], 0), ([' '], 0), ([' '], 0), ([M], 0), ([N], 0), _B, _NMAX, _BB, ([LDB], 0), (RESET_, 0), ([complex(0.0, 0.0)], 0))
                                    NC = NC + 1
                                    SIDES = _pad(SIDE, 1)
                                    UPLOS = _pad(UPLO, 1)
                                    TRANAS = _pad(TRANSA, 1)
                                    DIAGS = _pad(DIAG, 1)
                                    MS = M
                                    NS = N
                                    ALS = ALPHA
                                    for I in range(1, LAA + 1):
                                        AS_[oAS+I] = AA_[oAA+I]
                                    LDAS = LDA
                                    for I in range(1, LBB + 1):
                                        BS_[oBS+I] = BB_[oBB+I]
                                    LDBS = LDB
                                    if _scmp(SNAME[3:5], 'MM') == 0:
                                        ctrmm(([SIDE], 0), ([UPLO], 0), ([TRANSA], 0), ([DIAG], 0), ([M], 0), ([N], 0), ([ALPHA], 0), _AA, ([LDA], 0), _BB, ([LDB], 0))
                                    elif _scmp(SNAME[3:5], 'SM') == 0:
                                        ctrsm(([SIDE], 0), ([UPLO], 0), ([TRANSA], 0), ([DIAG], 0), ([M], 0), ([N], 0), ([ALPHA], 0), _AA, ([LDA], 0), _BB, ([LDB], 0))
                                    if numxer((NERR_, 0)) != 0:
                                        if KPRINT >= 2:
                                            _io.write(NOUT, "' ******* FATAL ERROR - ERROR-EXIT TAKEN ON VALID CALL *',      '******'", [])
                                        FATAL_[oFATAL] = True
                                    ISAME[0] = _scmp(SIDES, SIDE) == 0
                                    ISAME[1] = _scmp(UPLOS, UPLO) == 0
                                    ISAME[2] = _scmp(TRANAS, TRANSA) == 0
                                    ISAME[3] = _scmp(DIAGS, DIAG) == 0
                                    ISAME[4] = MS == M
                                    ISAME[5] = NS == N
                                    ISAME[6] = ALS == ALPHA
                                    ISAME[7] = lce(_AS, _AA, ([LAA], 0))
                                    ISAME[8] = LDAS == LDA
                                    if NULL:
                                        ISAME[9] = lce(_BS, _BB, ([LBB], 0))
                                    else:
                                        ISAME[9] = lceres((['GE'], 0), ([' '], 0), ([M], 0), ([N], 0), _BS, _BB, ([LDB], 0))
                                    ISAME[10] = LDBS == LDB
                                    for I in range(1, NARGS + 1):
                                        if not ISAME[I-1]:
                                            FATAL_[oFATAL] = True
                                            if KPRINT >= 2:
                                                _io.write(NOUT, "' ******* FATAL ERROR - PARAMETER NUMBER ', I2, ' WAS CH',      'ANGED INCORRECTLY *******'", [I])
                                    FTL_[0] = False
                                    if not NULL:
                                        if _scmp(SNAME[3:5], 'MM') == 0:
                                            if LEFT:
                                                cmmch(([TRANSA], 0), (['N'], 0), ([M], 0), ([N], 0), ([M], 0), ([ALPHA], 0), _A, _NMAX, _B, _NMAX, ([complex(0.0, 0.0)], 0), _C, _NMAX, _CT, _G, _BB, ([LDB], 0), _EPS, (ERR_, 0), (FTL_, 0), _NOUT, ([True], 0), _KPRINT)
                                            else:
                                                cmmch((['N'], 0), ([TRANSA], 0), ([M], 0), ([N], 0), ([N], 0), ([ALPHA], 0), _B, _NMAX, _A, _NMAX, ([complex(0.0, 0.0)], 0), _C, _NMAX, _CT, _G, _BB, ([LDB], 0), _EPS, (ERR_, 0), (FTL_, 0), _NOUT, ([True], 0), _KPRINT)
                                        elif _scmp(SNAME[3:5], 'SM') == 0:
                                            for J in range(1, N + 1):
                                                for I in range(1, M + 1):
                                                    C_[oC+I+J*s1C] = BB_[oBB+I + (J - 1)*LDB]
                                                    BB_[oBB+I + (J - 1)*LDB] = ALPHA*B_[oB+I+J*s1B]
                                            if LEFT:
                                                cmmch(([TRANSA], 0), (['N'], 0), ([M], 0), ([N], 0), ([M], 0), ([complex(1.0, 0.0)], 0), _A, _NMAX, _C, _NMAX, ([complex(0.0, 0.0)], 0), _B, _NMAX, _CT, _G, _BB, ([LDB], 0), _EPS, (ERR_, 0), (FTL_, 0), _NOUT, ([False], 0), _KPRINT)
                                            else:
                                                cmmch((['N'], 0), ([TRANSA], 0), ([M], 0), ([N], 0), ([N], 0), ([complex(1.0, 0.0)], 0), _C, _NMAX, _A, _NMAX, ([complex(0.0, 0.0)], 0), _B, _NMAX, _CT, _G, _BB, ([LDB], 0), _EPS, (ERR_, 0), (FTL_, 0), _NOUT, ([False], 0), _KPRINT)
                                        ERRMAX = max(ERRMAX, ERR_[0])
                                    if FTL_[0]:
                                        FATAL_[oFATAL] = True
                                        if KPRINT >= 3:
                                            _io.write(NOUT, "' ******* ', A6, ' FAILED ON CALL NUMBER:'", [SNAME])
                                            _io.write(NOUT, "1X, I6, ': ', A6, '(', 4( '''', A1, ''',' ), 2( I3, ',' ),      '(', F4.1, ',', F4.1, '), A,', I3, ', B,', I3, ')         ',      '      .'", [NC, SNAME, SIDE, UPLO, TRANSA, DIAG, M, N, ALPHA, LDA, LDB])
                if _j:
                    _j = 0; continue
    if not FATAL_[oFATAL]:
        if KPRINT >= 3:
            if ERRMAX < THRESH:
                _io.write(NOUT, "' ', A6, ' PASSED THE COMPUTATIONAL TESTS (', I6, ' CALL',      'S)'", [SNAME, NC])
            else:
                _io.write(NOUT, "' ', A6, ' COMPLETED THE COMPUTATIONAL TESTS (', I6, ' C',      'ALLS)', /' ******* BUT WITH MAXIMUM TEST RATIO', F8.2,           ' - SUSPECT *******'", [SNAME, NC, ERRMAX])
    return
