def dintp(_X, _Y, _XOUT, _YOUT, _YPOUT, _NEQN, _KOLD, _PHI, _IVC, _IV, _KGI, _GI, _ALPHA, _OG, _OW, _OX, _OY):
    """Approximate the solution at XOUT by evaluating the polynomial computed in DSTEPS at XOUT.  Must be used in conjunction with DSTEPS."""
    X = _X[0][_X[1]]
    XOUT = _XOUT[0][_XOUT[1]]
    NEQN = _NEQN[0][_NEQN[1]]
    KOLD = _KOLD[0][_KOLD[1]]
    IVC = _IVC[0][_IVC[1]]
    KGI = _KGI[0][_KGI[1]]
    OX = _OX[0][_OX[1]]
    I = IQ = IW = J = JQ = KP1 = KP2 = L = M = 0
    ALP = GDI = GDIF = GAMMA = H = HI = HMU = RMU = SIGMA = TEMP1 = TEMP2 = TEMP3 = 0.0
    XI = XIM1 = XIQ = 0.0
    Y_, oY_ = _Y
    oY = oY_ - 1
    YOUT_, oYOUT_ = _YOUT
    oYOUT = oYOUT_ - 1
    YPOUT_, oYPOUT_ = _YPOUT
    oYPOUT = oYPOUT_ - 1
    PHI_, oPHI_ = _PHI
    s1PHI = NEQN
    oPHI = oPHI_ - s1PHI - 1
    IV_, oIV_ = _IV
    oIV = oIV_ - 1
    GI_, oGI_ = _GI
    oGI = oGI_ - 1
    ALPHA_, oALPHA_ = _ALPHA
    oALPHA = oALPHA_ - 1
    OG_, oOG_ = _OG
    oOG = oOG_ - 1
    OW_, oOW_ = _OW
    oOW = oOW_ - 1
    OY_, oOY_ = _OY
    oOY = oOY_ - 1
    C = [0.0]*13
    G = [0.0]*13
    W = [0.0]*13
    _p1 = 0
    while True:
        if _p1 == 0:
            KP1 = KOLD + 1
            KP2 = KOLD + 2
            HI = XOUT - OX
            H = X - OX
            XI = HI/H
            XIM1 = XI - 1.0
            XIQ = XI
            for IQ in range(1, KP1 + 1):
                XIQ = XI*XIQ
                TEMP1 = float(IQ*(IQ + 1))
                W[IQ-1] = XIQ/TEMP1
            if not KOLD <= KGI:
                if not IVC > 0:
                    GDI = 1.0/TEMP1
                    M = 2
                else:
                    IW = IV_[oIV+IVC]
                    GDI = OW_[oOW+IW]
                    M = KOLD - IW + 3
                if M > KOLD:
                    _p1 = 60
                    continue
                _r2 = range(M, KOLD + 1)
                for I in _r2:
                    GDI = OW_[oOW+KP2 - I] - ALPHA_[oALPHA+I]*GDI
                else: I = _r2.start + len(_r2)*_r2.step
            else:
                GDI = GI_[oGI+KOLD]
            _p1 = 60
        if _p1 == 60:
            G[0] = XI
            G[1] = 0.5*XI*XI
            C[0] = 1.0
            C[1] = XI
            if not KOLD < 2:
                _r3 = range(2, KOLD + 1)
                for I in _r3:
                    ALP = ALPHA_[oALPHA+I]
                    GAMMA = 1.0 + XIM1*ALP
                    L = KP2 - I
                    for JQ in range(1, L + 1):
                        W[JQ-1] = GAMMA*W[JQ-1] - ALP*W[JQ]
                    G[I] = W[0]
                    C[I] = GAMMA*C[I-1]
                else: I = _r3.start + len(_r3)*_r3.step
            SIGMA = (W[1] - XIM1*W[0])/GDI
            RMU = XIM1*C[KP1-1]/GDI
            HMU = RMU/H
            _r4 = range(1, NEQN + 1)
            for L in _r4:
                YOUT_[oYOUT+L] = 0.0
                YPOUT_[oYPOUT+L] = 0.0
            else: L = _r4.start + len(_r4)*_r4.step
            for J in range(1, KOLD + 1):
                I = KP2 - J
                GDIF = OG_[oOG+I] - OG_[oOG+I-1]
                TEMP2 = G[I-1] - G[I-2] - SIGMA*GDIF
                TEMP3 = C[I-1] - C[I-2] + RMU*GDIF
                _r5 = range(1, NEQN + 1)
                for L in _r5:
                    YOUT_[oYOUT+L] = YOUT_[oYOUT+L] + TEMP2*PHI_[oPHI+L+I*s1PHI]
                    YPOUT_[oYPOUT+L] = YPOUT_[oYPOUT+L] + TEMP3*PHI_[oPHI+L+I*s1PHI]
                else: L = _r5.start + len(_r5)*_r5.step
            _r6 = range(1, NEQN + 1)
            for L in _r6:
                YOUT_[oYOUT+L] = (1.0 - SIGMA)*OY_[oOY+L] + SIGMA*Y_[oY+L] + H*(YOUT_[oYOUT+L] + (G[0] - SIGMA*OG_[oOG+1])*PHI_[oPHI+L+s1PHI])
                YPOUT_[oYPOUT+L] = HMU*(OY_[oOY+L] - Y_[oY+L]) + (YPOUT_[oYPOUT+L] + (C[0] + RMU*OG_[oOG+1])*PHI_[oPHI+L+s1PHI])
            else: L = _r6.start + len(_r6)*_r6.step
            return
        break
