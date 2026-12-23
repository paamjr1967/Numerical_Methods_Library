from .._rt import _pow

def dqmomo(_ALFA, _BETA, _RI, _RJ, _RG, _RH, _INTEGR):
    """This routine computes modified Chebyshev moments.  The K-th modified Chebyshev moment is defined as the integral over (-1,1) of W(X)*T(K,X), where T(K,X) is the Chebyshev polynomial of degree K."""
    ALFA = _ALFA[0][_ALFA[1]]
    BETA = _BETA[0][_BETA[1]]
    INTEGR = _INTEGR[0][_INTEGR[1]]
    ALFP1 = ALFP2 = AN = ANM1 = BETP1 = BETP2 = RALF = RBET = 0.0
    I = IM1 = 0
    RI_, oRI_ = _RI
    oRI = oRI_ - 1
    RJ_, oRJ_ = _RJ
    oRJ = oRJ_ - 1
    RG_, oRG_ = _RG
    oRG = oRG_ - 1
    RH_, oRH_ = _RH
    oRH = oRH_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            ALFP1 = ALFA + 1.0
            BETP1 = BETA + 1.0
            ALFP2 = ALFA + 2.0
            BETP2 = BETA + 2.0
            RALF = _pow(2.0, ALFP1)
            RBET = _pow(2.0, BETP1)
            RI_[oRI+1] = RALF/ALFP1
            RJ_[oRJ+1] = RBET/BETP1
            RI_[oRI+2] = RI_[oRI+1]*ALFA/ALFP2
            RJ_[oRJ+2] = RJ_[oRJ+1]*BETA/BETP2
            AN = 2.0
            ANM1 = 1.0
            for I in range(3, 26):
                RI_[oRI+I] = -((RALF + AN*(AN - ALFP2)*RI_[oRI+I-1])/(ANM1*(AN + ALFP1)))
                RJ_[oRJ+I] = -((RBET + AN*(AN - BETP2)*RJ_[oRJ+I-1])/(ANM1*(AN + BETP1)))
                ANM1 = AN
                AN = AN + 1.0
            if INTEGR != 1:
                if INTEGR != 3:
                    RG_[oRG+1] = -(RI_[oRI+1]/ALFP1)
                    RG_[oRG+2] = -((RALF + RALF)/(ALFP2*ALFP2)) - RG_[oRG+1]
                    AN = 2.0
                    ANM1 = 1.0
                    IM1 = 2
                    for I in range(3, 26):
                        RG_[oRG+I] = -((AN*(AN - ALFP2)*RG_[oRG+IM1] - AN*RI_[oRI+IM1] + ANM1*RI_[oRI+I])/(ANM1*(AN + ALFP1)))
                        ANM1 = AN
                        AN = AN + 1.0
                        IM1 = I
                    if INTEGR == 2:
                        _p1 = 70
                        continue
                RH_[oRH+1] = -(RJ_[oRJ+1]/BETP1)
                RH_[oRH+2] = -((RBET + RBET)/(BETP2*BETP2)) - RH_[oRH+1]
                AN = 2.0
                ANM1 = 1.0
                IM1 = 2
                for I in range(3, 26):
                    RH_[oRH+I] = -((AN*(AN - BETP2)*RH_[oRH+IM1] - AN*RJ_[oRJ+IM1] + ANM1*RJ_[oRJ+I])/(ANM1*(AN + BETP1)))
                    ANM1 = AN
                    AN = AN + 1.0
                    IM1 = I
                for I in range(2, 26, 2):
                    RH_[oRH+I] = -RH_[oRH+I]
            _p1 = 70
        if _p1 == 70:
            for I in range(2, 26, 2):
                RJ_[oRJ+I] = -RJ_[oRJ+I]
            return
        break
