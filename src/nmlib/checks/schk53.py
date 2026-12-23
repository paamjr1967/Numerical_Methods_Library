from .._rt import _io, _pad, _scmp
from .lse import lse
from .lseres import lseres
from ..routines.numxer import numxer
from .smake3 import smake3
from .smmch import smmch
from ..routines.ssyr2k import ssyr2k

ICHU = 'UL'
ICHT = 'NTC'

def schk53(_SNAME, _EPS, _THRESH, _NOUT, _KPRINT, _FATAL, _NIDIM, _IDIM, _NALF, _ALF, _NBET, _BET, _NMAX, _AB, _AA, _AS, _BB, _BS, _C, _CC, _CS, _CT, _G, _W):
    """Quick check for SSYR2K."""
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
    ALPHA = ALS = BETA = BETS = ERRMAX = 0.0
    I = IA = IB = ICT = ICU = IK = IN = J = JC = JJ = K = LAA = 0
    LBB = LCC = LDA = LDAS = LDB = LDBS = LDC = LDCS = N = NA = NARGS = NC = 0
    NS = KS = LJ = MA = JJAB = 0
    NULL = TRAN = UPPER = False
    UPLO = UPLOS = TRANS = TRANSS = ' '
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
            NULL = N <= 0
            for IK in range(1, NIDIM + 1):
                K = IDIM_[oIDIM+IK]
                for ICT in range(1, 4):
                    TRANS = _pad(ICHT[ICT - 1:ICT], 1)
                    TRAN = _scmp(TRANS, 'T') == 0 or _scmp(TRANS, 'C') == 0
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
                            smake3((['GE'], 0), ([' '], 0), ([' '], 0), ([MA], 0), ([NA], 0), _AB, ([2*NMAX], 0), _AA, ([LDA], 0), (RESET_, 0), ([0.0], 0))
                        else:
                            smake3((['GE'], 0), ([' '], 0), ([' '], 0), ([MA], 0), ([NA], 0), _AB, _NMAX, _AA, ([LDA], 0), (RESET_, 0), ([0.0], 0))
                        LDB = LDA
                        LBB = LAA
                        if TRAN:
                            smake3((['GE'], 0), ([' '], 0), ([' '], 0), ([MA], 0), ([NA], 0), (AB_, oAB+K+1), ([2*NMAX], 0), _BB, ([LDB], 0), (RESET_, 0), ([0.0], 0))
                        else:
                            smake3((['GE'], 0), ([' '], 0), ([' '], 0), ([MA], 0), ([NA], 0), (AB_, oAB+K*NMAX+1), _NMAX, _BB, ([LDB], 0), (RESET_, 0), ([0.0], 0))
                        for ICU in range(1, 3):
                            UPLO = _pad(ICHU[ICU - 1:ICU], 1)
                            UPPER = _scmp(UPLO, 'U') == 0
                            for IA in range(1, NALF + 1):
                                ALPHA = ALF_[oALF+IA]
                                for IB in range(1, NBET + 1):
                                    BETA = BET_[oBET+IB]
                                    smake3((['SY'], 0), ([UPLO], 0), ([' '], 0), ([N], 0), ([N], 0), _C, _NMAX, _CC, ([LDC], 0), (RESET_, 0), ([0.0], 0))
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
                                    BETS = BETA
                                    for I in range(1, LCC + 1):
                                        CS_[oCS+I] = CC_[oCC+I]
                                    LDCS = LDC
                                    ssyr2k(([UPLO], 0), ([TRANS], 0), ([N], 0), ([K], 0), ([ALPHA], 0), _AA, ([LDA], 0), _BB, ([LDB], 0), ([BETA], 0), _CC, ([LDC], 0))
                                    if numxer((NERR_, 0)) != 0:
                                        if KPRINT >= 2:
                                            _io.write(NOUT, "' ******* FATAL ERROR - ERROR-EXIT TAKEN ON VALID CALL *',      '******'", [])
                                        FATAL_[oFATAL] = True
                                    ISAME[0] = _scmp(UPLOS, UPLO) == 0
                                    ISAME[1] = _scmp(TRANSS, TRANS) == 0
                                    ISAME[2] = NS == N
                                    ISAME[3] = KS == K
                                    ISAME[4] = ALS == ALPHA
                                    ISAME[5] = lse(_AS, _AA, ([LAA], 0))
                                    ISAME[6] = LDAS == LDA
                                    ISAME[7] = lse(_BS, _BB, ([LBB], 0))
                                    ISAME[8] = LDBS == LDB
                                    ISAME[9] = BETS == BETA
                                    if NULL:
                                        ISAME[10] = lse(_CS, _CC, ([LCC], 0))
                                    else:
                                        ISAME[10] = lseres((['SY'], 0), ([UPLO], 0), ([N], 0), ([N], 0), _CS, _CC, ([LDC], 0))
                                    ISAME[11] = LDCS == LDC
                                    for I in range(1, NARGS + 1):
                                        if not ISAME[I-1]:
                                            FATAL_[oFATAL] = True
                                            if KPRINT >= 2:
                                                _io.write(NOUT, "' ******* FATAL ERROR - PARAMETER NUMBER ', I2, ' WAS CH',      'ANGED INCORRECTLY *******'", [I])
                                    if not NULL:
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
                                                    W_[oW+I] = AB_[oAB+(J - 1)*2*NMAX + K + I]
                                                    W_[oW+K + I] = AB_[oAB+(J - 1)*2*NMAX + I]
                                                FTL_[0] = False
                                                smmch((['T'], 0), (['N'], 0), ([LJ], 0), ([1], 0), ([2*K], 0), ([ALPHA], 0), (AB_, oAB+JJAB), ([2*NMAX], 0), _W, ([2*NMAX], 0), ([BETA], 0), (C_, oC+JJ+J*s1C), _NMAX, _CT, _G, (CC_, oCC+JC), ([LDC], 0), _EPS, (ERR_, 0), (FTL_, 0), _NOUT, ([True], 0), _KPRINT)
                                            else:
                                                for I in range(1, K + 1):
                                                    W_[oW+I] = AB_[oAB+(K + I - 1)*NMAX + J]
                                                    W_[oW+K + I] = AB_[oAB+(I - 1)*NMAX + J]
                                                FTL_[0] = False
                                                smmch((['N'], 0), (['N'], 0), ([LJ], 0), ([1], 0), ([2*K], 0), ([ALPHA], 0), (AB_, oAB+JJ), _NMAX, _W, ([2*NMAX], 0), ([BETA], 0), (C_, oC+JJ+J*s1C), _NMAX, _CT, _G, (CC_, oCC+JC), ([LDC], 0), _EPS, (ERR_, 0), (FTL_, 0), _NOUT, ([True], 0), _KPRINT)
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
                                                    _io.write(NOUT, "1X, I6, ': ', A6, '(', 2( '''', A1, ''',' ), 2( I3, ',' ),      F4.1, ', A,', I3, ', B,', I3, ',', F4.1, ', C,', I3, ')   ',      ' .'", [NC, SNAME, UPLO, TRANS, N, K, ALPHA, LDA, LDB, BETA, LDC])
    if not FATAL_[oFATAL]:
        if KPRINT >= 3:
            if ERRMAX < THRESH:
                _io.write(NOUT, "' ', A6, ' PASSED THE COMPUTATIONAL TESTS (', I6, ' CALL',      'S)'", [SNAME, NC])
            else:
                _io.write(NOUT, "' ', A6, ' COMPLETED THE COMPUTATIONAL TESTS (', I6, ' C',      'ALLS)', /' ******* BUT WITH MAXIMUM TEST RATIO', F8.2,           ' - SUSPECT *******'", [SNAME, NC, ERRMAX])
    return
