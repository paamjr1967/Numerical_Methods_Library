from .._rt import _io, _pad, _scmp
from ..routines.cher2k import cher2k
from .cmake3 import cmake3
from .cmmch import cmmch
from ..routines.csyr2k import csyr2k
from .lce import lce
from .lceres import lceres
from ..routines.numxer import numxer

ICHU = 'UL'
ICHT = 'NC'

def cchk53(_SNAME, _EPS, _THRESH, _NOUT, _KPRINT, _FATAL, _NIDIM, _IDIM, _NALF, _ALF, _NBET, _BET, _NMAX, _AB, _AA, _AS, _BB, _BS, _C, _CC, _CS, _CT, _G, _W):
    """Quick check for CHER2K and CSYR2K."""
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
    ALPHA = ALS = BETA = BETS = complex(0.0, 0.0)
    ERRMAX = RBETA = RBETS = 0.0
    I = IA = IB = ICT = ICU = IK = IN = J = JC = JJ = JJAB = K = 0
    KS = LAA = LBB = LCC = LDA = LDAS = LDB = LDBS = LDC = LDCS = LJ = MA = 0
    N = NA = NARGS = NC = NS = 0
    CONJ = NULL = TRAN = UPPER = False
    TRANS = TRANSS = UPLO = TRANST = UPLOS = ' '
    IDIM_, oIDIM_ = _IDIM
    oIDIM = oIDIM_ - 1
    ALF_, oALF_ = _ALF
    oALF = oALF_ - 1
    BET_, oBET_ = _BET
    oBET = oBET_ - 1
    AB_, oAB_ = _AB
    oAB = oAB_ - 1
    AA_, oAA_ = _AA
    oAA = oAA_ - 1
    AS_, oAS_ = _AS
    oAS = oAS_ - 1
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
    W_, oW_ = _W
    oW = oW_ - 1
    ISAME = [False]*313
    CONJ = _scmp(SNAME[1:3], 'HE') == 0
    NARGS = 12
    NC = 0
    RESET_[0] = True
    ERRMAX = 0.0
    for IN in range(1, NIDIM + 1):
        N = IDIM_[oIDIM+IN]
        LDC = N
        if LDC < NMAX:
            LDC = LDC + 1
        if not LDC > NMAX:
            LCC = LDC*N
            for IK in range(1, NIDIM + 1):
                K = IDIM_[oIDIM+IK]
                for ICT in range(1, 3):
                    TRANS = _pad(ICHT[ICT - 1:ICT], 1)
                    TRAN = _scmp(TRANS, 'C') == 0
                    if TRAN and not CONJ:
                        TRANS = _pad('T', 1)
                    if TRAN:
                        MA = K
                        NA = N
                    else:
                        MA = N
                        NA = K
                    LDA = MA
                    if LDA < NMAX:
                        LDA = LDA + 1
                    if not LDA > NMAX:
                        LAA = LDA*NA
                        if TRAN:
                            cmake3((['GE'], 0), ([' '], 0), ([' '], 0), ([MA], 0), ([NA], 0), _AB, ([2*NMAX], 0), _AA, ([LDA], 0), (RESET_, 0), ([complex(0.0, 0.0)], 0))
                        else:
                            cmake3((['GE'], 0), ([' '], 0), ([' '], 0), ([MA], 0), ([NA], 0), _AB, _NMAX, _AA, ([LDA], 0), (RESET_, 0), ([complex(0.0, 0.0)], 0))
                        LDB = LDA
                        LBB = LAA
                        if TRAN:
                            cmake3((['GE'], 0), ([' '], 0), ([' '], 0), ([MA], 0), ([NA], 0), (AB_, oAB+K+1), ([2*NMAX], 0), _BB, ([LDB], 0), (RESET_, 0), ([complex(0.0, 0.0)], 0))
                        else:
                            cmake3((['GE'], 0), ([' '], 0), ([' '], 0), ([MA], 0), ([NA], 0), (AB_, oAB+K*NMAX+1), _NMAX, _BB, ([LDB], 0), (RESET_, 0), ([complex(0.0, 0.0)], 0))
                        for ICU in range(1, 3):
                            UPLO = _pad(ICHU[ICU - 1:ICU], 1)
                            UPPER = _scmp(UPLO, 'U') == 0
                            for IA in range(1, NALF + 1):
                                ALPHA = ALF_[oALF+IA]
                                for IB in range(1, NBET + 1):
                                    BETA = BET_[oBET+IB]
                                    if CONJ:
                                        RBETA = BETA.real
                                        BETA = complex(RBETA, 0.0)
                                    NULL = N <= 0
                                    if CONJ:
                                        NULL = NULL or (K <= 0 or ALPHA == complex(0.0, 0.0)) and RBETA == 1.0
                                    cmake3(([SNAME[1:3]], 0), ([UPLO], 0), ([' '], 0), ([N], 0), ([N], 0), _C, _NMAX, _CC, ([LDC], 0), (RESET_, 0), ([complex(0.0, 0.0)], 0))
                                    NC = NC + 1
                                    UPLOS = _pad(UPLO, 1)
                                    TRANSS = _pad(TRANS, 1)
                                    NS = N
                                    KS = K
                                    ALS = ALPHA
                                    for I in range(1, LAA + 1):
                                        AS_[oAS+I] = AA_[oAA+I]
                                    LDAS = LDA
                                    for I in range(1, LBB + 1):
                                        BS_[oBS+I] = BB_[oBB+I]
                                    LDBS = LDB
                                    if CONJ:
                                        RBETS = RBETA
                                    else:
                                        BETS = BETA
                                    for I in range(1, LCC + 1):
                                        CS_[oCS+I] = CC_[oCC+I]
                                    LDCS = LDC
                                    if CONJ:
                                        cher2k(([UPLO], 0), ([TRANS], 0), ([N], 0), ([K], 0), ([ALPHA], 0), _AA, ([LDA], 0), _BB, ([LDB], 0), ([RBETA], 0), _CC, ([LDC], 0))
                                    else:
                                        csyr2k(([UPLO], 0), ([TRANS], 0), ([N], 0), ([K], 0), ([ALPHA], 0), _AA, ([LDA], 0), _BB, ([LDB], 0), ([BETA], 0), _CC, ([LDC], 0))
                                    if numxer((NERR_, 0)) != 0:
                                        if KPRINT >= 2:
                                            _io.write(NOUT, "' ******* FATAL ERROR - ERROR-EXIT TAKEN ON VALID CALL *',      '******'", [])
                                        FATAL_[oFATAL] = True
                                    ISAME[0] = _scmp(UPLOS, UPLO) == 0
                                    ISAME[1] = _scmp(TRANSS, TRANS) == 0
                                    ISAME[2] = NS == N
                                    ISAME[3] = KS == K
                                    ISAME[4] = ALS == ALPHA
                                    ISAME[5] = lce(_AS, _AA, ([LAA], 0))
                                    ISAME[6] = LDAS == LDA
                                    ISAME[7] = lce(_BS, _BB, ([LBB], 0))
                                    ISAME[8] = LDBS == LDB
                                    if CONJ:
                                        ISAME[9] = RBETS == RBETA
                                    else:
                                        ISAME[9] = BETS == BETA
                                    if NULL:
                                        ISAME[10] = lce(_CS, _CC, ([LCC], 0))
                                    else:
                                        ISAME[10] = lceres((['HE'], 0), ([UPLO], 0), ([N], 0), ([N], 0), _CS, _CC, ([LDC], 0))
                                    ISAME[11] = LDCS == LDC
                                    for I in range(1, NARGS + 1):
                                        if not ISAME[I-1]:
                                            FATAL_[oFATAL] = True
                                            if KPRINT >= 2:
                                                _io.write(NOUT, "' ******* FATAL ERROR - PARAMETER NUMBER ', I2, ' WAS CH',      'ANGED INCORRECTLY *******'", [I])
                                    if not NULL:
                                        if CONJ:
                                            TRANST = _pad('C', 1)
                                        else:
                                            TRANST = _pad('T', 1)
                                        JJAB = 1
                                        JC = 1
                                        for J in range(1, N + 1):
                                            if UPPER:
                                                JJ = 1
                                                LJ = J
                                            else:
                                                JJ = J
                                                LJ = N - J + 1
                                            if TRAN:
                                                for I in range(1, K + 1):
                                                    W_[oW+I] = ALPHA*AB_[oAB+(J - 1)*2*NMAX + K + I]
                                                    if CONJ:
                                                        W_[oW+K + I] = ALPHA.conjugate()*AB_[oAB+(J - 1)*2*NMAX + I]
                                                    else:
                                                        W_[oW+K + I] = ALPHA*AB_[oAB+(J - 1)*2*NMAX + I]
                                                FTL_[0] = False
                                                cmmch(([TRANST], 0), (['N'], 0), ([LJ], 0), ([1], 0), ([2*K], 0), ([complex(1.0, 0.0)], 0), (AB_, oAB+JJAB), ([2*NMAX], 0), _W, ([2*NMAX], 0), ([BETA], 0), (C_, oC+JJ+J*s1C), _NMAX, _CT, _G, (CC_, oCC+JC), ([LDC], 0), _EPS, (ERR_, 0), (FTL_, 0), _NOUT, ([True], 0), _KPRINT)
                                            else:
                                                for I in range(1, K + 1):
                                                    if CONJ:
                                                        W_[oW+I] = ALPHA*AB_[oAB+(K + I - 1)*NMAX + J].conjugate()
                                                        W_[oW+K + I] = (ALPHA*AB_[oAB+(I - 1)*NMAX + J]).conjugate()
                                                    else:
                                                        W_[oW+I] = ALPHA*AB_[oAB+(K + I - 1)*NMAX + J]
                                                        W_[oW+K + I] = ALPHA*AB_[oAB+(I - 1)*NMAX + J]
                                                FTL_[0] = False
                                                cmmch((['N'], 0), (['N'], 0), ([LJ], 0), ([1], 0), ([2*K], 0), ([complex(1.0, 0.0)], 0), (AB_, oAB+JJ), _NMAX, _W, ([2*NMAX], 0), ([BETA], 0), (C_, oC+JJ+J*s1C), _NMAX, _CT, _G, (CC_, oCC+JC), ([LDC], 0), _EPS, (ERR_, 0), (FTL_, 0), _NOUT, ([True], 0), _KPRINT)
                                            if UPPER:
                                                JC = JC + LDC
                                            else:
                                                JC = JC + LDC + 1
                                                if TRAN:
                                                    JJAB = JJAB + 2*NMAX
                                            ERRMAX = max(ERRMAX, ERR_[0])
                                            if FTL_[0]:
                                                FATAL_[oFATAL] = True
                                                if KPRINT >= 3:
                                                    _io.write(NOUT, "' ******* ', A6, ' FAILED ON CALL NUMBER:'", [SNAME])
                                                    if CONJ:
                                                        _io.write(NOUT, "1X, I6, ': ', A6, '(', 2( '''', A1, ''',' ), 2( I3, ',' ),      '(', F4.1, ',', F4.1, '), A,', I3, ', B,', I3, ',', F4.1,         ', C,', I3, ')           .'", [NC, SNAME, UPLO, TRANS, N, K, ALPHA, LDA, LDB, RBETA, LDC])
                                                    else:
                                                        _io.write(NOUT, "1X, I6, ': ', A6, '(', 2( '''', A1, ''',' ), 2( I3, ',' ),      '(', F4.1, ',', F4.1, '), A,', I3, ', B,', I3, ',(', F4.1,        ',', F4.1, '), C,', I3, ')    .'", [NC, SNAME, UPLO, TRANS, N, K, ALPHA, LDA, LDB, BETA, LDC])
    if not FATAL_[oFATAL]:
        if KPRINT >= 3:
            if ERRMAX < THRESH:
                _io.write(NOUT, "' ', A6, ' PASSED THE COMPUTATIONAL TESTS (', I6, ' CALL',      'S)'", [SNAME, NC])
            else:
                _io.write(NOUT, "' ', A6, ' COMPLETED THE COMPUTATIONAL TESTS (', I6, ' C',      'ALLS)', /' ******* BUT WITH MAXIMUM TEST RATIO', F8.2,           ' - SUSPECT *******'", [SNAME, NC, ERRMAX])
    return
