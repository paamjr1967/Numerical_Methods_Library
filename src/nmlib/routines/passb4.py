from .._rt import _idiv

def passb4(_IDO, _L1, _CC, _CH, _WA1, _WA2, _WA3):
    """Calculate the fast Fourier transform of subvectors of length four."""
    IDO = _IDO[0][_IDO[1]]
    L1 = _L1[0][_L1[1]]
    I = K = 0
    TI1 = TI2 = TI3 = TR4 = TR1 = TR2 = TI4 = TR3 = CR3 = CI3 = CR2 = CR4 = 0.0
    CI2 = CI4 = 0.0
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
    if IDO != 2:
        if _idiv(IDO, 2) < L1:
            for I in range(2, IDO + 1, 2):
                for K in range(1, L1 + 1):
                    TI1 = CC_[oCC+I+s1CC+K*s2CC] - CC_[oCC+I+3*s1CC+K*s2CC]
                    TI2 = CC_[oCC+I+s1CC+K*s2CC] + CC_[oCC+I+3*s1CC+K*s2CC]
                    TI3 = CC_[oCC+I+2*s1CC+K*s2CC] + CC_[oCC+I+4*s1CC+K*s2CC]
                    TR4 = CC_[oCC+I+4*s1CC+K*s2CC] - CC_[oCC+I+2*s1CC+K*s2CC]
                    TR1 = CC_[oCC+I+s1CC+K*s2CC-1] - CC_[oCC+I+3*s1CC+K*s2CC-1]
                    TR2 = CC_[oCC+I+s1CC+K*s2CC-1] + CC_[oCC+I+3*s1CC+K*s2CC-1]
                    TI4 = CC_[oCC+I+2*s1CC+K*s2CC-1] - CC_[oCC+I+4*s1CC+K*s2CC-1]
                    TR3 = CC_[oCC+I+2*s1CC+K*s2CC-1] + CC_[oCC+I+4*s1CC+K*s2CC-1]
                    CH_[oCH+I+K*s1CH+s2CH-1] = TR2 + TR3
                    CR3 = TR2 - TR3
                    CH_[oCH+I+K*s1CH+s2CH] = TI2 + TI3
                    CI3 = TI2 - TI3
                    CR2 = TR1 + TR4
                    CR4 = TR1 - TR4
                    CI2 = TI1 + TI4
                    CI4 = TI1 - TI4
                    CH_[oCH+I+K*s1CH+2*s2CH-1] = WA1_[oWA1+I-1]*CR2 - WA1_[oWA1+I]*CI2
                    CH_[oCH+I+K*s1CH+2*s2CH] = WA1_[oWA1+I-1]*CI2 + WA1_[oWA1+I]*CR2
                    CH_[oCH+I+K*s1CH+3*s2CH-1] = WA2_[oWA2+I-1]*CR3 - WA2_[oWA2+I]*CI3
                    CH_[oCH+I+K*s1CH+3*s2CH] = WA2_[oWA2+I-1]*CI3 + WA2_[oWA2+I]*CR3
                    CH_[oCH+I+K*s1CH+4*s2CH-1] = WA3_[oWA3+I-1]*CR4 - WA3_[oWA3+I]*CI4
                    CH_[oCH+I+K*s1CH+4*s2CH] = WA3_[oWA3+I-1]*CI4 + WA3_[oWA3+I]*CR4
            return
        for K in range(1, L1 + 1):
            for I in range(2, IDO + 1, 2):
                TI1 = CC_[oCC+I+s1CC+K*s2CC] - CC_[oCC+I+3*s1CC+K*s2CC]
                TI2 = CC_[oCC+I+s1CC+K*s2CC] + CC_[oCC+I+3*s1CC+K*s2CC]
                TI3 = CC_[oCC+I+2*s1CC+K*s2CC] + CC_[oCC+I+4*s1CC+K*s2CC]
                TR4 = CC_[oCC+I+4*s1CC+K*s2CC] - CC_[oCC+I+2*s1CC+K*s2CC]
                TR1 = CC_[oCC+I+s1CC+K*s2CC-1] - CC_[oCC+I+3*s1CC+K*s2CC-1]
                TR2 = CC_[oCC+I+s1CC+K*s2CC-1] + CC_[oCC+I+3*s1CC+K*s2CC-1]
                TI4 = CC_[oCC+I+2*s1CC+K*s2CC-1] - CC_[oCC+I+4*s1CC+K*s2CC-1]
                TR3 = CC_[oCC+I+2*s1CC+K*s2CC-1] + CC_[oCC+I+4*s1CC+K*s2CC-1]
                CH_[oCH+I+K*s1CH+s2CH-1] = TR2 + TR3
                CR3 = TR2 - TR3
                CH_[oCH+I+K*s1CH+s2CH] = TI2 + TI3
                CI3 = TI2 - TI3
                CR2 = TR1 + TR4
                CR4 = TR1 - TR4
                CI2 = TI1 + TI4
                CI4 = TI1 - TI4
                CH_[oCH+I+K*s1CH+2*s2CH-1] = WA1_[oWA1+I-1]*CR2 - WA1_[oWA1+I]*CI2
                CH_[oCH+I+K*s1CH+2*s2CH] = WA1_[oWA1+I-1]*CI2 + WA1_[oWA1+I]*CR2
                CH_[oCH+I+K*s1CH+3*s2CH-1] = WA2_[oWA2+I-1]*CR3 - WA2_[oWA2+I]*CI3
                CH_[oCH+I+K*s1CH+3*s2CH] = WA2_[oWA2+I-1]*CI3 + WA2_[oWA2+I]*CR3
                CH_[oCH+I+K*s1CH+4*s2CH-1] = WA3_[oWA3+I-1]*CR4 - WA3_[oWA3+I]*CI4
                CH_[oCH+I+K*s1CH+4*s2CH] = WA3_[oWA3+I-1]*CI4 + WA3_[oWA3+I]*CR4
        return
    for K in range(1, L1 + 1):
        TI1 = CC_[oCC+s1CC+K*s2CC+2] - CC_[oCC+3*s1CC+K*s2CC+2]
        TI2 = CC_[oCC+s1CC+K*s2CC+2] + CC_[oCC+3*s1CC+K*s2CC+2]
        TR4 = CC_[oCC+4*s1CC+K*s2CC+2] - CC_[oCC+2*s1CC+K*s2CC+2]
        TI3 = CC_[oCC+2*s1CC+K*s2CC+2] + CC_[oCC+4*s1CC+K*s2CC+2]
        TR1 = CC_[oCC+s1CC+K*s2CC+1] - CC_[oCC+3*s1CC+K*s2CC+1]
        TR2 = CC_[oCC+s1CC+K*s2CC+1] + CC_[oCC+3*s1CC+K*s2CC+1]
        TI4 = CC_[oCC+2*s1CC+K*s2CC+1] - CC_[oCC+4*s1CC+K*s2CC+1]
        TR3 = CC_[oCC+2*s1CC+K*s2CC+1] + CC_[oCC+4*s1CC+K*s2CC+1]
        CH_[oCH+K*s1CH+s2CH+1] = TR2 + TR3
        CH_[oCH+K*s1CH+3*s2CH+1] = TR2 - TR3
        CH_[oCH+K*s1CH+s2CH+2] = TI2 + TI3
        CH_[oCH+K*s1CH+3*s2CH+2] = TI2 - TI3
        CH_[oCH+K*s1CH+2*s2CH+1] = TR1 + TR4
        CH_[oCH+K*s1CH+4*s2CH+1] = TR1 - TR4
        CH_[oCH+K*s1CH+2*s2CH+2] = TI1 + TI4
        CH_[oCH+K*s1CH+4*s2CH+2] = TI1 - TI4
    return
