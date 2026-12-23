from .._rt import _io, _scmp, sqrt

def cmvch(_TRANS, _M, _N, _ALPHA, _A, _NMAX, _X, _INCX, _BETA, _Y, _INCY, _YT, _G, _YY, _EPS, _ERR, _FTL, _NOUT, _MV, _KPRINT):
    """Check the results of the computational tests."""
    TRANS = _TRANS[0][_TRANS[1]]
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    ALPHA = _ALPHA[0][_ALPHA[1]]
    NMAX = _NMAX[0][_NMAX[1]]
    INCX = _INCX[0][_INCX[1]]
    BETA = _BETA[0][_BETA[1]]
    INCY = _INCY[0][_INCY[1]]
    EPS = _EPS[0][_EPS[1]]
    ERR_, oERR = _ERR
    FTL_, oFTL = _FTL
    NOUT = _NOUT[0][_NOUT[1]]
    MV = _MV[0][_MV[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    C = complex(0.0, 0.0)
    ERRI = 0.0
    I = INCXL = INCYL = IY = J = JX = K = KX = KY = ML = NL = 0
    CTRAN = TRAN = False
    A_, oA_ = _A
    s1A = NMAX
    oA = oA_ - s1A - 1
    X_, oX_ = _X
    oX = oX_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    YT_, oYT_ = _YT
    oYT = oYT_ - 1
    G_, oG_ = _G
    oG = oG_ - 1
    YY_, oYY_ = _YY
    oYY = oYY_ - 1
    def ABS1(C_f): return abs(C_f.real) + abs(C_f.imag)
    TRAN = _scmp(TRANS, 'T') == 0
    CTRAN = _scmp(TRANS, 'C') == 0
    if TRAN or CTRAN:
        ML = N
        NL = M
    else:
        ML = M
        NL = N
    if INCX < 0:
        KX = NL
        INCXL = -1
    else:
        KX = 1
        INCXL = 1
    if INCY < 0:
        KY = ML
        INCYL = -1
    else:
        KY = 1
        INCYL = 1
    IY = KY
    for I in range(1, ML + 1):
        YT_[oYT+IY] = complex(0.0, 0.0)
        G_[oG+IY] = 0.0
        JX = KX
        if TRAN:
            for J in range(1, NL + 1):
                YT_[oYT+IY] = YT_[oYT+IY] + A_[oA+J+I*s1A]*X_[oX+JX]
                G_[oG+IY] = G_[oG+IY] + ABS1(A_[oA+J+I*s1A])*ABS1(X_[oX+JX])
                JX = JX + INCXL
        elif CTRAN:
            for J in range(1, NL + 1):
                YT_[oYT+IY] = YT_[oYT+IY] + A_[oA+J+I*s1A].conjugate()*X_[oX+JX]
                G_[oG+IY] = G_[oG+IY] + ABS1(A_[oA+J+I*s1A])*ABS1(X_[oX+JX])
                JX = JX + INCXL
        else:
            for J in range(1, NL + 1):
                YT_[oYT+IY] = YT_[oYT+IY] + A_[oA+I+J*s1A]*X_[oX+JX]
                G_[oG+IY] = G_[oG+IY] + ABS1(A_[oA+I+J*s1A])*ABS1(X_[oX+JX])
                JX = JX + INCXL
        YT_[oYT+IY] = ALPHA*YT_[oYT+IY] + BETA*Y_[oY+IY]
        G_[oG+IY] = ABS1(ALPHA)*G_[oG+IY] + ABS1(BETA)*ABS1(Y_[oY+IY])
        IY = IY + INCYL
    ERR_[oERR] = complex(0.0, 0.0).real
    for I in range(1, ML + 1):
        ERRI = abs(YT_[oYT+I] - YY_[oYY+1 + (I - 1)*abs(INCY)])/EPS
        if G_[oG+I] != 0.0:
            ERRI = ERRI/G_[oG+I]
        ERR_[oERR] = max(ERR_[oERR], ERRI)
        if ERR_[oERR]*sqrt(EPS) >= 1.0:
            FTL_[oFTL] = True
            if KPRINT >= 2:
                _io.write(NOUT, "' ******* FATAL ERROR - COMPUTED RESULT IS LESS THAN HAL',      'F ACCURATE *******', /'                       EXPECTED RE',      'SULT                    COMPUTED RESULT'", [])
                for K in range(1, ML + 1):
                    if MV:
                        _io.write(NOUT, "1X, I7, 2( '  (', G15.6, ',', G15.6, ')' )", [K, YT_[oYT+K], YY_[oYY+1 + (K - 1)*abs(INCY)]])
                    else:
                        _io.write(NOUT, "1X, I7, 2( '  (', G15.6, ',', G15.6, ')' )", [I, YY_[oYY+1 + (K - 1)*abs(INCY)], YT_[oYT+K]])
    return
