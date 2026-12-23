from .._rt import _io, _scmp, sqrt

def smmch(_TRANSA, _TRANSB, _M, _N, _KK, _ALPHA, _A, _LDA, _B, _LDB, _BETA, _C, _LDC, _CT, _G, _CC, _LDCC, _EPS, _ERR, _FTL, _NOUT, _MV, _KPRINT):
    """Check the results of the computational tests."""
    TRANSA = _TRANSA[0][_TRANSA[1]]
    TRANSB = _TRANSB[0][_TRANSB[1]]
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    KK = _KK[0][_KK[1]]
    ALPHA = _ALPHA[0][_ALPHA[1]]
    LDA = _LDA[0][_LDA[1]]
    LDB = _LDB[0][_LDB[1]]
    BETA = _BETA[0][_BETA[1]]
    LDC = _LDC[0][_LDC[1]]
    LDCC = _LDCC[0][_LDCC[1]]
    EPS = _EPS[0][_EPS[1]]
    ERR_, oERR = _ERR
    FTL_, oFTL = _FTL
    NOUT = _NOUT[0][_NOUT[1]]
    MV = _MV[0][_MV[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    ERRI = 0.0
    I = J = K = 0
    TRANA = TRANB = False
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    B_, oB_ = _B
    s1B = LDB
    oB = oB_ - s1B - 1
    C_, oC_ = _C
    s1C = LDC
    oC = oC_ - s1C - 1
    CT_, oCT_ = _CT
    oCT = oCT_ - 1
    G_, oG_ = _G
    oG = oG_ - 1
    CC_, oCC_ = _CC
    s1CC = LDCC
    oCC = oCC_ - s1CC - 1
    TRANA = _scmp(TRANSA, 'T') == 0 or _scmp(TRANSA, 'C') == 0
    TRANB = _scmp(TRANSB, 'T') == 0 or _scmp(TRANSB, 'C') == 0
    for J in range(1, N + 1):
        for I in range(1, M + 1):
            CT_[oCT+I] = 0.0
            G_[oG+I] = 0.0
        if not TRANA and not TRANB:
            for K in range(1, KK + 1):
                for I in range(1, M + 1):
                    CT_[oCT+I] = CT_[oCT+I] + A_[oA+I+K*s1A]*B_[oB+K+J*s1B]
                    G_[oG+I] = G_[oG+I] + abs(A_[oA+I+K*s1A])*abs(B_[oB+K+J*s1B])
        elif TRANA and not TRANB:
            for K in range(1, KK + 1):
                for I in range(1, M + 1):
                    CT_[oCT+I] = CT_[oCT+I] + A_[oA+K+I*s1A]*B_[oB+K+J*s1B]
                    G_[oG+I] = G_[oG+I] + abs(A_[oA+K+I*s1A])*abs(B_[oB+K+J*s1B])
        elif not TRANA and TRANB:
            for K in range(1, KK + 1):
                for I in range(1, M + 1):
                    CT_[oCT+I] = CT_[oCT+I] + A_[oA+I+K*s1A]*B_[oB+J+K*s1B]
                    G_[oG+I] = G_[oG+I] + abs(A_[oA+I+K*s1A])*abs(B_[oB+J+K*s1B])
        elif TRANA and TRANB:
            for K in range(1, KK + 1):
                for I in range(1, M + 1):
                    CT_[oCT+I] = CT_[oCT+I] + A_[oA+K+I*s1A]*B_[oB+J+K*s1B]
                    G_[oG+I] = G_[oG+I] + abs(A_[oA+K+I*s1A])*abs(B_[oB+J+K*s1B])
        for I in range(1, M + 1):
            CT_[oCT+I] = ALPHA*CT_[oCT+I] + BETA*C_[oC+I+J*s1C]
            G_[oG+I] = abs(ALPHA)*G_[oG+I] + abs(BETA)*abs(C_[oC+I+J*s1C])
        ERR_[oERR] = 0.0
        for I in range(1, M + 1):
            ERRI = abs(CT_[oCT+I] - CC_[oCC+I+J*s1CC])/EPS
            if G_[oG+I] != 0.0:
                ERRI = ERRI/G_[oG+I]
            ERR_[oERR] = max(ERR_[oERR], ERRI)
            if ERR_[oERR]*sqrt(EPS) >= 1.0:
                FTL_[oFTL] = True
                if KPRINT >= 2:
                    _io.write(NOUT, "' ******* FATAL ERROR - COMPUTED RESULT IS LESS THAN HAL',      'F ACCURATE *******', /'           EXPECTED RESULT   COMPU',      'TED RESULT'", [])
                    for K in range(1, M + 1):
                        if MV:
                            _io.write(NOUT, '1X, I7, 2G18.6', [K, CT_[oCT+K], CC_[oCC+K+J*s1CC]])
                        else:
                            _io.write(NOUT, '1X, I7, 2G18.6', [K, CC_[oCC+K+J*s1CC], CT_[oCT+K]])
    return
