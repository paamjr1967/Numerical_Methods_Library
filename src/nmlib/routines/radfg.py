from .._rt import _idiv, atan, cos, sin

def radfg(_IDO, _IP, _L1, _IDL1, _CC, _C1, _C2, _CH, _CH2, _WA):
    """Calculate the fast Fourier transform of subvectors of arbitrary length."""
    IDO = _IDO[0][_IDO[1]]
    IP = _IP[0][_IP[1]]
    L1 = _L1[0][_L1[1]]
    IDL1 = _IDL1[0][_IDL1[1]]
    TPI = ARG = DCP = DSP = AR1 = AI1 = AR1H = DC2 = DS2 = AR2 = AI2 = AR2H = 0.0
    IPPH = IPP2 = IDP2 = NBD = IK = J = K = IS = IDIJ = I = JC = L = 0
    LC = J2 = IC = 0
    CC_, oCC_ = _CC
    s1CC = IDO
    s2CC = s1CC*IP
    oCC = oCC_ - s1CC - s2CC - 1
    C1_, oC1_ = _C1
    s1C1 = IDO
    s2C1 = s1C1*L1
    oC1 = oC1_ - s1C1 - s2C1 - 1
    C2_, oC2_ = _C2
    s1C2 = IDL1
    oC2 = oC2_ - s1C2 - 1
    CH_, oCH_ = _CH
    s1CH = IDO
    s2CH = s1CH*L1
    oCH = oCH_ - s1CH - s2CH - 1
    CH2_, oCH2_ = _CH2
    s1CH2 = IDL1
    oCH2 = oCH2_ - s1CH2 - 1
    WA_, oWA_ = _WA
    oWA = oWA_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            TPI = 8.0*atan(1.0)
            ARG = TPI/IP
            DCP = cos(ARG)
            DSP = sin(ARG)
            IPPH = _idiv(IP + 1, 2)
            IPP2 = IP + 2
            IDP2 = IDO + 2
            NBD = _idiv(IDO - 1, 2)
            if IDO != 1:
                for IK in range(1, IDL1 + 1):
                    CH2_[oCH2+IK+s1CH2] = C2_[oC2+IK+s1C2]
                for J in range(2, IP + 1):
                    for K in range(1, L1 + 1):
                        CH_[oCH+K*s1CH+J*s2CH+1] = C1_[oC1+K*s1C1+J*s2C1+1]
                if not NBD > L1:
                    IS = -IDO
                    for J in range(2, IP + 1):
                        IS = IS + IDO
                        IDIJ = IS
                        for I in range(3, IDO + 1, 2):
                            IDIJ = IDIJ + 2
                            for K in range(1, L1 + 1):
                                CH_[oCH+I+K*s1CH+J*s2CH-1] = WA_[oWA+IDIJ-1]*C1_[oC1+I+K*s1C1+J*s2C1-1] + WA_[oWA+IDIJ]*C1_[oC1+I+K*s1C1+J*s2C1]
                                CH_[oCH+I+K*s1CH+J*s2CH] = WA_[oWA+IDIJ-1]*C1_[oC1+I+K*s1C1+J*s2C1] - WA_[oWA+IDIJ]*C1_[oC1+I+K*s1C1+J*s2C1-1]
                else:
                    IS = -IDO
                    for J in range(2, IP + 1):
                        IS = IS + IDO
                        for K in range(1, L1 + 1):
                            IDIJ = IS
                            for I in range(3, IDO + 1, 2):
                                IDIJ = IDIJ + 2
                                CH_[oCH+I+K*s1CH+J*s2CH-1] = WA_[oWA+IDIJ-1]*C1_[oC1+I+K*s1C1+J*s2C1-1] + WA_[oWA+IDIJ]*C1_[oC1+I+K*s1C1+J*s2C1]
                                CH_[oCH+I+K*s1CH+J*s2CH] = WA_[oWA+IDIJ-1]*C1_[oC1+I+K*s1C1+J*s2C1] - WA_[oWA+IDIJ]*C1_[oC1+I+K*s1C1+J*s2C1-1]
                if not NBD < L1:
                    for J in range(2, IPPH + 1):
                        JC = IPP2 - J
                        for K in range(1, L1 + 1):
                            for I in range(3, IDO + 1, 2):
                                C1_[oC1+I+K*s1C1+J*s2C1-1] = CH_[oCH+I+K*s1CH+J*s2CH-1] + CH_[oCH+I+K*s1CH+JC*s2CH-1]
                                C1_[oC1+I+K*s1C1+JC*s2C1-1] = CH_[oCH+I+K*s1CH+J*s2CH] - CH_[oCH+I+K*s1CH+JC*s2CH]
                                C1_[oC1+I+K*s1C1+J*s2C1] = CH_[oCH+I+K*s1CH+J*s2CH] + CH_[oCH+I+K*s1CH+JC*s2CH]
                                C1_[oC1+I+K*s1C1+JC*s2C1] = CH_[oCH+I+K*s1CH+JC*s2CH-1] - CH_[oCH+I+K*s1CH+J*s2CH-1]
                    _p1 = 121
                    continue
                for J in range(2, IPPH + 1):
                    JC = IPP2 - J
                    for I in range(3, IDO + 1, 2):
                        for K in range(1, L1 + 1):
                            C1_[oC1+I+K*s1C1+J*s2C1-1] = CH_[oCH+I+K*s1CH+J*s2CH-1] + CH_[oCH+I+K*s1CH+JC*s2CH-1]
                            C1_[oC1+I+K*s1C1+JC*s2C1-1] = CH_[oCH+I+K*s1CH+J*s2CH] - CH_[oCH+I+K*s1CH+JC*s2CH]
                            C1_[oC1+I+K*s1C1+J*s2C1] = CH_[oCH+I+K*s1CH+J*s2CH] + CH_[oCH+I+K*s1CH+JC*s2CH]
                            C1_[oC1+I+K*s1C1+JC*s2C1] = CH_[oCH+I+K*s1CH+JC*s2CH-1] - CH_[oCH+I+K*s1CH+J*s2CH-1]
            else:
                for IK in range(1, IDL1 + 1):
                    C2_[oC2+IK+s1C2] = CH2_[oCH2+IK+s1CH2]
            _p1 = 121
        if _p1 == 121:
            for J in range(2, IPPH + 1):
                JC = IPP2 - J
                for K in range(1, L1 + 1):
                    C1_[oC1+K*s1C1+J*s2C1+1] = CH_[oCH+K*s1CH+J*s2CH+1] + CH_[oCH+K*s1CH+JC*s2CH+1]
                    C1_[oC1+K*s1C1+JC*s2C1+1] = CH_[oCH+K*s1CH+JC*s2CH+1] - CH_[oCH+K*s1CH+J*s2CH+1]
            AR1 = 1.0
            AI1 = 0.0
            for L in range(2, IPPH + 1):
                LC = IPP2 - L
                AR1H = DCP*AR1 - DSP*AI1
                AI1 = DCP*AI1 + DSP*AR1
                AR1 = AR1H
                for IK in range(1, IDL1 + 1):
                    CH2_[oCH2+IK+L*s1CH2] = C2_[oC2+IK+s1C2] + AR1*C2_[oC2+IK+2*s1C2]
                    CH2_[oCH2+IK+LC*s1CH2] = AI1*C2_[oC2+IK+IP*s1C2]
                DC2 = AR1
                DS2 = AI1
                AR2 = AR1
                AI2 = AI1
                for J in range(3, IPPH + 1):
                    JC = IPP2 - J
                    AR2H = DC2*AR2 - DS2*AI2
                    AI2 = DC2*AI2 + DS2*AR2
                    AR2 = AR2H
                    for IK in range(1, IDL1 + 1):
                        CH2_[oCH2+IK+L*s1CH2] = CH2_[oCH2+IK+L*s1CH2] + AR2*C2_[oC2+IK+J*s1C2]
                        CH2_[oCH2+IK+LC*s1CH2] = CH2_[oCH2+IK+LC*s1CH2] + AI2*C2_[oC2+IK+JC*s1C2]
            for J in range(2, IPPH + 1):
                for IK in range(1, IDL1 + 1):
                    CH2_[oCH2+IK+s1CH2] = CH2_[oCH2+IK+s1CH2] + C2_[oC2+IK+J*s1C2]
            if not IDO < L1:
                for K in range(1, L1 + 1):
                    for I in range(1, IDO + 1):
                        CC_[oCC+I+s1CC+K*s2CC] = CH_[oCH+I+K*s1CH+s2CH]
            else:
                for I in range(1, IDO + 1):
                    for K in range(1, L1 + 1):
                        CC_[oCC+I+s1CC+K*s2CC] = CH_[oCH+I+K*s1CH+s2CH]
            for J in range(2, IPPH + 1):
                JC = IPP2 - J
                J2 = J + J
                for K in range(1, L1 + 1):
                    CC_[oCC+IDO+(J2 - 2)*s1CC+K*s2CC] = CH_[oCH+K*s1CH+J*s2CH+1]
                    CC_[oCC+(J2 - 1)*s1CC+K*s2CC+1] = CH_[oCH+K*s1CH+JC*s2CH+1]
            if IDO == 1:
                return
            if NBD < L1:
                for J in range(2, IPPH + 1):
                    JC = IPP2 - J
                    J2 = J + J
                    for I in range(3, IDO + 1, 2):
                        IC = IDP2 - I
                        for K in range(1, L1 + 1):
                            CC_[oCC+I+(J2 - 1)*s1CC+K*s2CC-1] = CH_[oCH+I+K*s1CH+J*s2CH-1] + CH_[oCH+I+K*s1CH+JC*s2CH-1]
                            CC_[oCC+IC+(J2 - 2)*s1CC+K*s2CC-1] = CH_[oCH+I+K*s1CH+J*s2CH-1] - CH_[oCH+I+K*s1CH+JC*s2CH-1]
                            CC_[oCC+I+(J2 - 1)*s1CC+K*s2CC] = CH_[oCH+I+K*s1CH+J*s2CH] + CH_[oCH+I+K*s1CH+JC*s2CH]
                            CC_[oCC+IC+(J2 - 2)*s1CC+K*s2CC] = CH_[oCH+I+K*s1CH+JC*s2CH] - CH_[oCH+I+K*s1CH+J*s2CH]
                return
            for J in range(2, IPPH + 1):
                JC = IPP2 - J
                J2 = J + J
                for K in range(1, L1 + 1):
                    for I in range(3, IDO + 1, 2):
                        IC = IDP2 - I
                        CC_[oCC+I+(J2 - 1)*s1CC+K*s2CC-1] = CH_[oCH+I+K*s1CH+J*s2CH-1] + CH_[oCH+I+K*s1CH+JC*s2CH-1]
                        CC_[oCC+IC+(J2 - 2)*s1CC+K*s2CC-1] = CH_[oCH+I+K*s1CH+J*s2CH-1] - CH_[oCH+I+K*s1CH+JC*s2CH-1]
                        CC_[oCC+I+(J2 - 1)*s1CC+K*s2CC] = CH_[oCH+I+K*s1CH+J*s2CH] + CH_[oCH+I+K*s1CH+JC*s2CH]
                        CC_[oCC+IC+(J2 - 2)*s1CC+K*s2CC] = CH_[oCH+I+K*s1CH+JC*s2CH] - CH_[oCH+I+K*s1CH+J*s2CH]
            return
        break
