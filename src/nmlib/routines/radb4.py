from .._rt import _idiv, _imod

def radb4(_IDO, _L1, _CC, _CH, _WA1, _WA2, _WA3):
    """Calculate the fast Fourier transform of subvectors of length four."""
    IDO = _IDO[0][_IDO[1]]
    L1 = _L1[0][_L1[1]]
    SQRT2 = TR1 = TR2 = TR3 = TR4 = TI1 = TI2 = TI3 = TI4 = CR3 = CI3 = CR2 = 0.0
    CR4 = CI2 = CI4 = 0.0
    K = IDP2 = I = IC = 0
    CC_, oCC_ = _CC
    s1CC = IDO
    s2CC = s1CC*4
    oCC = oCC_ - s1CC - s2CC - 1
    CH_, oCH_ = _CH
    s1CH = IDO
    s2CH = s1CH*L1
    oCH = oCH_ - s1CH - s2CH - 1
    WA1_, oWA1_ = _WA1
    oWA1 = oWA1_ - 1
    WA2_, oWA2_ = _WA2
    oWA2 = oWA2_ - 1
    WA3_, oWA3_ = _WA3
    oWA3 = oWA3_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            SQRT2 = 1.4142135623730951
            for K in range(1, L1 + 1):
                TR1 = CC_[oCC+s1CC+K*s2CC+1] - CC_[oCC+IDO+4*s1CC+K*s2CC]
                TR2 = CC_[oCC+s1CC+K*s2CC+1] + CC_[oCC+IDO+4*s1CC+K*s2CC]
                TR3 = CC_[oCC+IDO+2*s1CC+K*s2CC] + CC_[oCC+IDO+2*s1CC+K*s2CC]
                TR4 = CC_[oCC+3*s1CC+K*s2CC+1] + CC_[oCC+3*s1CC+K*s2CC+1]
                CH_[oCH+K*s1CH+s2CH+1] = TR2 + TR3
                CH_[oCH+K*s1CH+2*s2CH+1] = TR1 - TR4
                CH_[oCH+K*s1CH+3*s2CH+1] = TR2 - TR3
                CH_[oCH+K*s1CH+4*s2CH+1] = TR1 + TR4
            _t2 = IDO - 2
            if _t2 < 0:
                _p1 = 107
                continue
            if _t2 == 0:
                _p1 = 105
                continue
            _p1 = 102
            continue
        if _p1 == 102:
            IDP2 = IDO + 2
            if not _idiv(IDO - 1, 2) < L1:
                for K in range(1, L1 + 1):
                    for I in range(3, IDO + 1, 2):
                        IC = IDP2 - I
                        TI1 = CC_[oCC+I+s1CC+K*s2CC] + CC_[oCC+IC+4*s1CC+K*s2CC]
                        TI2 = CC_[oCC+I+s1CC+K*s2CC] - CC_[oCC+IC+4*s1CC+K*s2CC]
                        TI3 = CC_[oCC+I+3*s1CC+K*s2CC] - CC_[oCC+IC+2*s1CC+K*s2CC]
                        TR4 = CC_[oCC+I+3*s1CC+K*s2CC] + CC_[oCC+IC+2*s1CC+K*s2CC]
                        TR1 = CC_[oCC+I+s1CC+K*s2CC-1] - CC_[oCC+IC+4*s1CC+K*s2CC-1]
                        TR2 = CC_[oCC+I+s1CC+K*s2CC-1] + CC_[oCC+IC+4*s1CC+K*s2CC-1]
                        TI4 = CC_[oCC+I+3*s1CC+K*s2CC-1] - CC_[oCC+IC+2*s1CC+K*s2CC-1]
                        TR3 = CC_[oCC+I+3*s1CC+K*s2CC-1] + CC_[oCC+IC+2*s1CC+K*s2CC-1]
                        CH_[oCH+I+K*s1CH+s2CH-1] = TR2 + TR3
                        CR3 = TR2 - TR3
                        CH_[oCH+I+K*s1CH+s2CH] = TI2 + TI3
                        CI3 = TI2 - TI3
                        CR2 = TR1 - TR4
                        CR4 = TR1 + TR4
                        CI2 = TI1 + TI4
                        CI4 = TI1 - TI4
                        CH_[oCH+I+K*s1CH+2*s2CH-1] = WA1_[oWA1+I-2]*CR2 - WA1_[oWA1+I-1]*CI2
                        CH_[oCH+I+K*s1CH+2*s2CH] = WA1_[oWA1+I-2]*CI2 + WA1_[oWA1+I-1]*CR2
                        CH_[oCH+I+K*s1CH+3*s2CH-1] = WA2_[oWA2+I-2]*CR3 - WA2_[oWA2+I-1]*CI3
                        CH_[oCH+I+K*s1CH+3*s2CH] = WA2_[oWA2+I-2]*CI3 + WA2_[oWA2+I-1]*CR3
                        CH_[oCH+I+K*s1CH+4*s2CH-1] = WA3_[oWA3+I-2]*CR4 - WA3_[oWA3+I-1]*CI4
                        CH_[oCH+I+K*s1CH+4*s2CH] = WA3_[oWA3+I-2]*CI4 + WA3_[oWA3+I-1]*CR4
            else:
                for I in range(3, IDO + 1, 2):
                    IC = IDP2 - I
                    for K in range(1, L1 + 1):
                        TI1 = CC_[oCC+I+s1CC+K*s2CC] + CC_[oCC+IC+4*s1CC+K*s2CC]
                        TI2 = CC_[oCC+I+s1CC+K*s2CC] - CC_[oCC+IC+4*s1CC+K*s2CC]
                        TI3 = CC_[oCC+I+3*s1CC+K*s2CC] - CC_[oCC+IC+2*s1CC+K*s2CC]
                        TR4 = CC_[oCC+I+3*s1CC+K*s2CC] + CC_[oCC+IC+2*s1CC+K*s2CC]
                        TR1 = CC_[oCC+I+s1CC+K*s2CC-1] - CC_[oCC+IC+4*s1CC+K*s2CC-1]
                        TR2 = CC_[oCC+I+s1CC+K*s2CC-1] + CC_[oCC+IC+4*s1CC+K*s2CC-1]
                        TI4 = CC_[oCC+I+3*s1CC+K*s2CC-1] - CC_[oCC+IC+2*s1CC+K*s2CC-1]
                        TR3 = CC_[oCC+I+3*s1CC+K*s2CC-1] + CC_[oCC+IC+2*s1CC+K*s2CC-1]
                        CH_[oCH+I+K*s1CH+s2CH-1] = TR2 + TR3
                        CR3 = TR2 - TR3
                        CH_[oCH+I+K*s1CH+s2CH] = TI2 + TI3
                        CI3 = TI2 - TI3
                        CR2 = TR1 - TR4
                        CR4 = TR1 + TR4
                        CI2 = TI1 + TI4
                        CI4 = TI1 - TI4
                        CH_[oCH+I+K*s1CH+2*s2CH-1] = WA1_[oWA1+I-2]*CR2 - WA1_[oWA1+I-1]*CI2
                        CH_[oCH+I+K*s1CH+2*s2CH] = WA1_[oWA1+I-2]*CI2 + WA1_[oWA1+I-1]*CR2
                        CH_[oCH+I+K*s1CH+3*s2CH-1] = WA2_[oWA2+I-2]*CR3 - WA2_[oWA2+I-1]*CI3
                        CH_[oCH+I+K*s1CH+3*s2CH] = WA2_[oWA2+I-2]*CI3 + WA2_[oWA2+I-1]*CR3
                        CH_[oCH+I+K*s1CH+4*s2CH-1] = WA3_[oWA3+I-2]*CR4 - WA3_[oWA3+I-1]*CI4
                        CH_[oCH+I+K*s1CH+4*s2CH] = WA3_[oWA3+I-2]*CI4 + WA3_[oWA3+I-1]*CR4
            if _imod(IDO, 2) == 1:
                return
            _p1 = 105
        if _p1 == 105:
            for K in range(1, L1 + 1):
                TI1 = CC_[oCC+2*s1CC+K*s2CC+1] + CC_[oCC+4*s1CC+K*s2CC+1]
                TI2 = CC_[oCC+4*s1CC+K*s2CC+1] - CC_[oCC+2*s1CC+K*s2CC+1]
                TR1 = CC_[oCC+IDO+s1CC+K*s2CC] - CC_[oCC+IDO+3*s1CC+K*s2CC]
                TR2 = CC_[oCC+IDO+s1CC+K*s2CC] + CC_[oCC+IDO+3*s1CC+K*s2CC]
                CH_[oCH+IDO+K*s1CH+s2CH] = TR2 + TR2
                CH_[oCH+IDO+K*s1CH+2*s2CH] = SQRT2*(TR1 - TI1)
                CH_[oCH+IDO+K*s1CH+3*s2CH] = TI2 + TI2
                CH_[oCH+IDO+K*s1CH+4*s2CH] = -(SQRT2*(TR1 + TI1))
            _p1 = 107
        if _p1 == 107:
            return
        break
