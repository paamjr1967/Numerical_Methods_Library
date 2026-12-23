from .._rt import _idiv, _imod

def radf4(_IDO, _L1, _CC, _CH, _WA1, _WA2, _WA3):
    """Calculate the fast Fourier transform of subvectors of length four."""
    IDO = _IDO[0][_IDO[1]]
    L1 = _L1[0][_L1[1]]
    HSQT2 = TR1 = TR2 = CR2 = CI2 = CR3 = CI3 = CR4 = CI4 = TR4 = TI1 = TI4 = 0.0
    TI2 = TI3 = TR3 = 0.0
    K = IDP2 = I = IC = 0
    CC_, oCC_ = _CC
    s1CC = IDO
    s2CC = s1CC*L1
    oCC = oCC_ - s1CC - s2CC - 1
    CH_, oCH_ = _CH
    s1CH = IDO
    s2CH = s1CH*4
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
            HSQT2 = 0.7071067811865476
            for K in range(1, L1 + 1):
                TR1 = CC_[oCC+K*s1CC+2*s2CC+1] + CC_[oCC+K*s1CC+4*s2CC+1]
                TR2 = CC_[oCC+K*s1CC+s2CC+1] + CC_[oCC+K*s1CC+3*s2CC+1]
                CH_[oCH+s1CH+K*s2CH+1] = TR1 + TR2
                CH_[oCH+IDO+4*s1CH+K*s2CH] = TR2 - TR1
                CH_[oCH+IDO+2*s1CH+K*s2CH] = CC_[oCC+K*s1CC+s2CC+1] - CC_[oCC+K*s1CC+3*s2CC+1]
                CH_[oCH+3*s1CH+K*s2CH+1] = CC_[oCC+K*s1CC+4*s2CC+1] - CC_[oCC+K*s1CC+2*s2CC+1]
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
                        CR2 = WA1_[oWA1+I-2]*CC_[oCC+I+K*s1CC+2*s2CC-1] + WA1_[oWA1+I-1]*CC_[oCC+I+K*s1CC+2*s2CC]
                        CI2 = WA1_[oWA1+I-2]*CC_[oCC+I+K*s1CC+2*s2CC] - WA1_[oWA1+I-1]*CC_[oCC+I+K*s1CC+2*s2CC-1]
                        CR3 = WA2_[oWA2+I-2]*CC_[oCC+I+K*s1CC+3*s2CC-1] + WA2_[oWA2+I-1]*CC_[oCC+I+K*s1CC+3*s2CC]
                        CI3 = WA2_[oWA2+I-2]*CC_[oCC+I+K*s1CC+3*s2CC] - WA2_[oWA2+I-1]*CC_[oCC+I+K*s1CC+3*s2CC-1]
                        CR4 = WA3_[oWA3+I-2]*CC_[oCC+I+K*s1CC+4*s2CC-1] + WA3_[oWA3+I-1]*CC_[oCC+I+K*s1CC+4*s2CC]
                        CI4 = WA3_[oWA3+I-2]*CC_[oCC+I+K*s1CC+4*s2CC] - WA3_[oWA3+I-1]*CC_[oCC+I+K*s1CC+4*s2CC-1]
                        TR1 = CR2 + CR4
                        TR4 = CR4 - CR2
                        TI1 = CI2 + CI4
                        TI4 = CI2 - CI4
                        TI2 = CC_[oCC+I+K*s1CC+s2CC] + CI3
                        TI3 = CC_[oCC+I+K*s1CC+s2CC] - CI3
                        TR2 = CC_[oCC+I+K*s1CC+s2CC-1] + CR3
                        TR3 = CC_[oCC+I+K*s1CC+s2CC-1] - CR3
                        CH_[oCH+I+s1CH+K*s2CH-1] = TR1 + TR2
                        CH_[oCH+IC+4*s1CH+K*s2CH-1] = TR2 - TR1
                        CH_[oCH+I+s1CH+K*s2CH] = TI1 + TI2
                        CH_[oCH+IC+4*s1CH+K*s2CH] = TI1 - TI2
                        CH_[oCH+I+3*s1CH+K*s2CH-1] = TI4 + TR3
                        CH_[oCH+IC+2*s1CH+K*s2CH-1] = TR3 - TI4
                        CH_[oCH+I+3*s1CH+K*s2CH] = TR4 + TI3
                        CH_[oCH+IC+2*s1CH+K*s2CH] = TR4 - TI3
            else:
                for I in range(3, IDO + 1, 2):
                    IC = IDP2 - I
                    for K in range(1, L1 + 1):
                        CR2 = WA1_[oWA1+I-2]*CC_[oCC+I+K*s1CC+2*s2CC-1] + WA1_[oWA1+I-1]*CC_[oCC+I+K*s1CC+2*s2CC]
                        CI2 = WA1_[oWA1+I-2]*CC_[oCC+I+K*s1CC+2*s2CC] - WA1_[oWA1+I-1]*CC_[oCC+I+K*s1CC+2*s2CC-1]
                        CR3 = WA2_[oWA2+I-2]*CC_[oCC+I+K*s1CC+3*s2CC-1] + WA2_[oWA2+I-1]*CC_[oCC+I+K*s1CC+3*s2CC]
                        CI3 = WA2_[oWA2+I-2]*CC_[oCC+I+K*s1CC+3*s2CC] - WA2_[oWA2+I-1]*CC_[oCC+I+K*s1CC+3*s2CC-1]
                        CR4 = WA3_[oWA3+I-2]*CC_[oCC+I+K*s1CC+4*s2CC-1] + WA3_[oWA3+I-1]*CC_[oCC+I+K*s1CC+4*s2CC]
                        CI4 = WA3_[oWA3+I-2]*CC_[oCC+I+K*s1CC+4*s2CC] - WA3_[oWA3+I-1]*CC_[oCC+I+K*s1CC+4*s2CC-1]
                        TR1 = CR2 + CR4
                        TR4 = CR4 - CR2
                        TI1 = CI2 + CI4
                        TI4 = CI2 - CI4
                        TI2 = CC_[oCC+I+K*s1CC+s2CC] + CI3
                        TI3 = CC_[oCC+I+K*s1CC+s2CC] - CI3
                        TR2 = CC_[oCC+I+K*s1CC+s2CC-1] + CR3
                        TR3 = CC_[oCC+I+K*s1CC+s2CC-1] - CR3
                        CH_[oCH+I+s1CH+K*s2CH-1] = TR1 + TR2
                        CH_[oCH+IC+4*s1CH+K*s2CH-1] = TR2 - TR1
                        CH_[oCH+I+s1CH+K*s2CH] = TI1 + TI2
                        CH_[oCH+IC+4*s1CH+K*s2CH] = TI1 - TI2
                        CH_[oCH+I+3*s1CH+K*s2CH-1] = TI4 + TR3
                        CH_[oCH+IC+2*s1CH+K*s2CH-1] = TR3 - TI4
                        CH_[oCH+I+3*s1CH+K*s2CH] = TR4 + TI3
                        CH_[oCH+IC+2*s1CH+K*s2CH] = TR4 - TI3
            if _imod(IDO, 2) == 1:
                return
            _p1 = 105
        if _p1 == 105:
            for K in range(1, L1 + 1):
                TI1 = -(HSQT2*(CC_[oCC+IDO+K*s1CC+2*s2CC] + CC_[oCC+IDO+K*s1CC+4*s2CC]))
                TR1 = HSQT2*(CC_[oCC+IDO+K*s1CC+2*s2CC] - CC_[oCC+IDO+K*s1CC+4*s2CC])
                CH_[oCH+IDO+s1CH+K*s2CH] = TR1 + CC_[oCC+IDO+K*s1CC+s2CC]
                CH_[oCH+IDO+3*s1CH+K*s2CH] = CC_[oCC+IDO+K*s1CC+s2CC] - TR1
                CH_[oCH+2*s1CH+K*s2CH+1] = TI1 - CC_[oCC+IDO+K*s1CC+3*s2CC]
                CH_[oCH+4*s1CH+K*s2CH+1] = TI1 + CC_[oCC+IDO+K*s1CC+3*s2CC]
            _p1 = 107
        if _p1 == 107:
            return
        break
