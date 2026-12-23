from .._rt import _io, _pad, _scmp
from ..routines.chemm import chemm
from .cmake3 import cmake3
from .cmmch import cmmch
from ..routines.csymm import csymm
from .lce import lce
from .lceres import lceres
from ..routines.numxer import numxer

ICHU = 'UL'
ICHS = 'LR'

def cchk23(_SNAME, _EPS, _THRESH, _NOUT, _KPRINT, _FATAL, _NIDIM, _IDIM, _NALF, _ALF, _NBET, _BET, _NMAX, _A, _AA, _AS, _B, _BB, _BS, _C, _CC, _CS, _CT, _G):
    """Quick check for CHEMM and CSYMM."""
    SNAME = _SNAME[0][_SNAME[1]]
    EPS = _EPS[0][_EPS[1]]
    THRESH = _THRESH[0][_THRESH[1]]
    NOUT = _NOUT[0][_NOUT[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    FATAL_, oFATAL = _FATAL
    NIDIM = _NIDIM[0][_NIDIM[1]]
    NALF = _NALF[0][_NALF[1]]
    NBET = _NBET[0][_NBET[1]]
    NMAX = _NMAX[0][_NMAX[1]]
    ERR_ = [0.0]
    NERR_ = [0]
    FTL_ = [False]
    RESET_ = [False]
    ALPHA = ALS = BETA = BLS = complex(0.0, 0.0)
    ERRMAX = 0.0
    I = IA = IB = ICS = ICU = IM = IN = LAA = LBB = LCC = LDA = LDAS = 0
    LDB = LDBS = LDC = LDCS = M = MS = N = NA = NARGS = NC = NS = 0
    CONJ = LEFT = NULL = False
    SIDE = SIDES = UPLO = UPLOS = ' '
    IDIM_, oIDIM_ = _IDIM
    oIDIM = oIDIM_ - 1
    ALF_, oALF_ = _ALF
    oALF = oALF_ - 1
    BET_, oBET_ = _BET
    oBET = oBET_ - 1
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
    C_, oC_ = _C
    s1C = NMAX
    oC = oC_ - s1C - 1
    CC_, oCC_ = _CC
    oCC = oCC_ - 1
    CS_, oCS_ = _CS
    oCS = oCS_ - 1
    CT_, oCT_ = _CT
    oCT = oCT_ - 1
    G_, oG_ = _G
    oG = oG_ - 1
    ISAME = [False]*313
    CONJ = _scmp(SNAME[1:3], 'HE') == 0
    NARGS = 12
    NC = 0
    RESET_[0] = True
    ERRMAX = 0.0
    for IM in range(1, NIDIM + 1):
        M = IDIM_[oIDIM+IM]
        for IN in range(1, NIDIM + 1):
            N = IDIM_[oIDIM+IN]
            LDC = M
            if LDC < NMAX:
                LDC = LDC + 1
            if not LDC > NMAX:
                LCC = LDC*N
                NULL = N <= 0 or M <= 0
                LDB = M
                if LDB < NMAX:
                    LDB = LDB + 1
                if LDB > NMAX:
                    continue
                LBB = LDB*N
                cmake3((['GE'], 0), ([' '], 0), ([' '], 0), ([M], 0), ([N], 0), _B, _NMAX, _BB, ([LDB], 0), (RESET_, 0), ([complex(0.0, 0.0)], 0))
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
                    if not LDA > NMAX:
                        LAA = LDA*NA
                        for ICU in range(1, 3):
                            UPLO = _pad(ICHU[ICU - 1:ICU], 1)
                            cmake3(([SNAME[1:3]], 0), ([UPLO], 0), ([' '], 0), ([NA], 0), ([NA], 0), _A, _NMAX, _AA, ([LDA], 0), (RESET_, 0), ([complex(0.0, 0.0)], 0))
                            for IA in range(1, NALF + 1):
                                ALPHA = ALF_[oALF+IA]
                                for IB in range(1, NBET + 1):
                                    BETA = BET_[oBET+IB]
                                    cmake3((['GE'], 0), ([' '], 0), ([' '], 0), ([M], 0), ([N], 0), _C, _NMAX, _CC, ([LDC], 0), (RESET_, 0), ([complex(0.0, 0.0)], 0))
                                    NC = NC + 1
                                    SIDES = _pad(SIDE, 1)
                                    UPLOS = _pad(UPLO, 1)
                                    MS = M
                                    NS = N
                                    ALS = ALPHA
                                    for I in range(1, LAA + 1):
                                        AS_[oAS+I] = AA_[oAA+I]
                                    LDAS = LDA
                                    for I in range(1, LBB + 1):
                                        BS_[oBS+I] = BB_[oBB+I]
                                    LDBS = LDB
                                    BLS = BETA
                                    for I in range(1, LCC + 1):
                                        CS_[oCS+I] = CC_[oCC+I]
                                    LDCS = LDC
                                    if CONJ:
                                        chemm(([SIDE], 0), ([UPLO], 0), ([M], 0), ([N], 0), ([ALPHA], 0), _AA, ([LDA], 0), _BB, ([LDB], 0), ([BETA], 0), _CC, ([LDC], 0))
                                    else:
                                        csymm(([SIDE], 0), ([UPLO], 0), ([M], 0), ([N], 0), ([ALPHA], 0), _AA, ([LDA], 0), _BB, ([LDB], 0), ([BETA], 0), _CC, ([LDC], 0))
                                    if numxer((NERR_, 0)) != 0:
                                        if KPRINT >= 2:
                                            _io.write(NOUT, "' ******* FATAL ERROR - ERROR-EXIT TAKEN ON VALID CALL *',      '******'", [])
                                        FATAL_[oFATAL] = True
                                    ISAME[0] = _scmp(SIDES, SIDE) == 0
                                    ISAME[1] = _scmp(UPLOS, UPLO) == 0
                                    ISAME[2] = MS == M
                                    ISAME[3] = NS == N
                                    ISAME[4] = ALS == ALPHA
                                    ISAME[5] = lce(_AS, _AA, ([LAA], 0))
                                    ISAME[6] = LDAS == LDA
                                    ISAME[7] = lce(_BS, _BB, ([LBB], 0))
                                    ISAME[8] = LDBS == LDB
                                    ISAME[9] = BLS == BETA
                                    if NULL:
                                        ISAME[10] = lce(_CS, _CC, ([LCC], 0))
                                    else:
                                        ISAME[10] = lceres((['GE'], 0), ([' '], 0), ([M], 0), ([N], 0), _CS, _CC, ([LDC], 0))
                                    ISAME[11] = LDCS == LDC
                                    for I in range(1, NARGS + 1):
                                        if not ISAME[I-1]:
                                            FATAL_[oFATAL] = True
                                            if KPRINT >= 2:
                                                _io.write(NOUT, "' ******* FATAL ERROR - PARAMETER NUMBER ', I2, ' WAS CH',      'ANGED INCORRECTLY *******'", [I])
                                    FTL_[0] = False
                                    if not NULL:
                                        if LEFT:
                                            cmmch((['N'], 0), (['N'], 0), ([M], 0), ([N], 0), ([M], 0), ([ALPHA], 0), _A, _NMAX, _B, _NMAX, ([BETA], 0), _C, _NMAX, _CT, _G, _CC, ([LDC], 0), _EPS, (ERR_, 0), (FTL_, 0), _NOUT, ([True], 0), _KPRINT)
                                        else:
                                            cmmch((['N'], 0), (['N'], 0), ([M], 0), ([N], 0), ([N], 0), ([ALPHA], 0), _B, _NMAX, _A, _NMAX, ([BETA], 0), _C, _NMAX, _CT, _G, _CC, ([LDC], 0), _EPS, (ERR_, 0), (FTL_, 0), _NOUT, ([True], 0), _KPRINT)
                                        ERRMAX = max(ERRMAX, ERR_[0])
                                    if FTL_[0]:
                                        FATAL_[oFATAL] = True
                                        if KPRINT >= 3:
                                            _io.write(NOUT, "' ******* ', A6, ' FAILED ON CALL NUMBER:'", [SNAME])
                                            _io.write(NOUT, "1X, I6, ': ', A6, '(', 2( '''', A1, ''',' ), 2( I3, ',' ),      '(', F4.1, ',', F4.1, '), A,', I3, ', B,', I3, ',(', F4.1,        ',', F4.1, '), C,', I3, ')    .'", [NC, SNAME, SIDE, UPLO, M, N, ALPHA, LDA, LDB, BETA, LDC])
    if not FATAL_[oFATAL]:
        if KPRINT >= 3:
            if ERRMAX < THRESH:
                _io.write(NOUT, "' ', A6, ' PASSED THE COMPUTATIONAL TESTS (', I6, ' CALL',      'S)'", [SNAME, NC])
            else:
                _io.write(NOUT, "' ', A6, ' COMPLETED THE COMPUTATIONAL TESTS (', I6, ' C',      'ALLS)', /' ******* BUT WITH MAXIMUM TEST RATIO', F8.2,           ' - SUSPECT *******'", [SNAME, NC, ERRMAX])
    return
