from .._rt import _idiv, atan, sin

def radf5(_IDO, _L1, _CC, _CH, _WA1, _WA2, _WA3, _WA4):
    """Calculate the fast Fourier transform of subvectors of length five."""
    IDO = _IDO[0][_IDO[1]]
    L1 = _L1[0][_L1[1]]
    PI = TR11 = TI11 = TR12 = TI12 = CR2 = CI5 = CR3 = CI4 = DR2 = DI2 = DR3 = 0.0
    DI3 = DR4 = DI4 = DR5 = DI5 = CR5 = CI2 = CR4 = CI3 = TR2 = TI2 = TR3 = 0.0
    TI3 = TR5 = TI5 = TR4 = TI4 = 0.0
    K = IDP2 = I = IC = 0
    CC_, oCC_ = _CC
    s1CC = IDO
    s2CC = s1CC*L1
    oCC = oCC_ - s1CC - s2CC - 1
    CH_, oCH_ = _CH
    s1CH = IDO
    s2CH = s1CH*5
    oCH = oCH_ - s1CH - s2CH - 1
    WA1_, oWA1_ = _WA1
    oWA1 = oWA1_ - 1
    WA2_, oWA2_ = _WA2
    oWA2 = oWA2_ - 1
    WA3_, oWA3_ = _WA3
    oWA3 = oWA3_ - 1
    WA4_, oWA4_ = _WA4
    oWA4 = oWA4_ - 1
    PI = 4.0*atan(1.0)
    TR11 = sin(0.1*PI)
    TI11 = sin(0.4*PI)
    TR12 = -sin(0.3*PI)
    TI12 = sin(0.2*PI)
    for K in range(1, L1 + 1):
        CR2 = CC_[oCC+K*s1CC+5*s2CC+1] + CC_[oCC+K*s1CC+2*s2CC+1]
        CI5 = CC_[oCC+K*s1CC+5*s2CC+1] - CC_[oCC+K*s1CC+2*s2CC+1]
        CR3 = CC_[oCC+K*s1CC+4*s2CC+1] + CC_[oCC+K*s1CC+3*s2CC+1]
        CI4 = CC_[oCC+K*s1CC+4*s2CC+1] - CC_[oCC+K*s1CC+3*s2CC+1]
        CH_[oCH+s1CH+K*s2CH+1] = CC_[oCC+K*s1CC+s2CC+1] + CR2 + CR3
        CH_[oCH+IDO+2*s1CH+K*s2CH] = CC_[oCC+K*s1CC+s2CC+1] + TR11*CR2 + TR12*CR3
        CH_[oCH+3*s1CH+K*s2CH+1] = TI11*CI5 + TI12*CI4
        CH_[oCH+IDO+4*s1CH+K*s2CH] = CC_[oCC+K*s1CC+s2CC+1] + TR12*CR2 + TR11*CR3
        CH_[oCH+5*s1CH+K*s2CH+1] = TI12*CI5 - TI11*CI4
    if IDO == 1:
        return
    IDP2 = IDO + 2
    if _idiv(IDO - 1, 2) < L1:
        for I in range(3, IDO + 1, 2):
            IC = IDP2 - I
            for K in range(1, L1 + 1):
                DR2 = WA1_[oWA1+I-2]*CC_[oCC+I+K*s1CC+2*s2CC-1] + WA1_[oWA1+I-1]*CC_[oCC+I+K*s1CC+2*s2CC]
                DI2 = WA1_[oWA1+I-2]*CC_[oCC+I+K*s1CC+2*s2CC] - WA1_[oWA1+I-1]*CC_[oCC+I+K*s1CC+2*s2CC-1]
                DR3 = WA2_[oWA2+I-2]*CC_[oCC+I+K*s1CC+3*s2CC-1] + WA2_[oWA2+I-1]*CC_[oCC+I+K*s1CC+3*s2CC]
                DI3 = WA2_[oWA2+I-2]*CC_[oCC+I+K*s1CC+3*s2CC] - WA2_[oWA2+I-1]*CC_[oCC+I+K*s1CC+3*s2CC-1]
                DR4 = WA3_[oWA3+I-2]*CC_[oCC+I+K*s1CC+4*s2CC-1] + WA3_[oWA3+I-1]*CC_[oCC+I+K*s1CC+4*s2CC]
                DI4 = WA3_[oWA3+I-2]*CC_[oCC+I+K*s1CC+4*s2CC] - WA3_[oWA3+I-1]*CC_[oCC+I+K*s1CC+4*s2CC-1]
                DR5 = WA4_[oWA4+I-2]*CC_[oCC+I+K*s1CC+5*s2CC-1] + WA4_[oWA4+I-1]*CC_[oCC+I+K*s1CC+5*s2CC]
                DI5 = WA4_[oWA4+I-2]*CC_[oCC+I+K*s1CC+5*s2CC] - WA4_[oWA4+I-1]*CC_[oCC+I+K*s1CC+5*s2CC-1]
                CR2 = DR2 + DR5
                CI5 = DR5 - DR2
                CR5 = DI2 - DI5
                CI2 = DI2 + DI5
                CR3 = DR3 + DR4
                CI4 = DR4 - DR3
                CR4 = DI3 - DI4
                CI3 = DI3 + DI4
                CH_[oCH+I+s1CH+K*s2CH-1] = CC_[oCC+I+K*s1CC+s2CC-1] + CR2 + CR3
                CH_[oCH+I+s1CH+K*s2CH] = CC_[oCC+I+K*s1CC+s2CC] + CI2 + CI3
                TR2 = CC_[oCC+I+K*s1CC+s2CC-1] + TR11*CR2 + TR12*CR3
                TI2 = CC_[oCC+I+K*s1CC+s2CC] + TR11*CI2 + TR12*CI3
                TR3 = CC_[oCC+I+K*s1CC+s2CC-1] + TR12*CR2 + TR11*CR3
                TI3 = CC_[oCC+I+K*s1CC+s2CC] + TR12*CI2 + TR11*CI3
                TR5 = TI11*CR5 + TI12*CR4
                TI5 = TI11*CI5 + TI12*CI4
                TR4 = TI12*CR5 - TI11*CR4
                TI4 = TI12*CI5 - TI11*CI4
                CH_[oCH+I+3*s1CH+K*s2CH-1] = TR2 + TR5
                CH_[oCH+IC+2*s1CH+K*s2CH-1] = TR2 - TR5
                CH_[oCH+I+3*s1CH+K*s2CH] = TI2 + TI5
                CH_[oCH+IC+2*s1CH+K*s2CH] = TI5 - TI2
                CH_[oCH+I+5*s1CH+K*s2CH-1] = TR3 + TR4
                CH_[oCH+IC+4*s1CH+K*s2CH-1] = TR3 - TR4
                CH_[oCH+I+5*s1CH+K*s2CH] = TI3 + TI4
                CH_[oCH+IC+4*s1CH+K*s2CH] = TI4 - TI3
        return
    for K in range(1, L1 + 1):
        for I in range(3, IDO + 1, 2):
            IC = IDP2 - I
            DR2 = WA1_[oWA1+I-2]*CC_[oCC+I+K*s1CC+2*s2CC-1] + WA1_[oWA1+I-1]*CC_[oCC+I+K*s1CC+2*s2CC]
            DI2 = WA1_[oWA1+I-2]*CC_[oCC+I+K*s1CC+2*s2CC] - WA1_[oWA1+I-1]*CC_[oCC+I+K*s1CC+2*s2CC-1]
            DR3 = WA2_[oWA2+I-2]*CC_[oCC+I+K*s1CC+3*s2CC-1] + WA2_[oWA2+I-1]*CC_[oCC+I+K*s1CC+3*s2CC]
            DI3 = WA2_[oWA2+I-2]*CC_[oCC+I+K*s1CC+3*s2CC] - WA2_[oWA2+I-1]*CC_[oCC+I+K*s1CC+3*s2CC-1]
            DR4 = WA3_[oWA3+I-2]*CC_[oCC+I+K*s1CC+4*s2CC-1] + WA3_[oWA3+I-1]*CC_[oCC+I+K*s1CC+4*s2CC]
            DI4 = WA3_[oWA3+I-2]*CC_[oCC+I+K*s1CC+4*s2CC] - WA3_[oWA3+I-1]*CC_[oCC+I+K*s1CC+4*s2CC-1]
            DR5 = WA4_[oWA4+I-2]*CC_[oCC+I+K*s1CC+5*s2CC-1] + WA4_[oWA4+I-1]*CC_[oCC+I+K*s1CC+5*s2CC]
            DI5 = WA4_[oWA4+I-2]*CC_[oCC+I+K*s1CC+5*s2CC] - WA4_[oWA4+I-1]*CC_[oCC+I+K*s1CC+5*s2CC-1]
            CR2 = DR2 + DR5
            CI5 = DR5 - DR2
            CR5 = DI2 - DI5
            CI2 = DI2 + DI5
            CR3 = DR3 + DR4
            CI4 = DR4 - DR3
            CR4 = DI3 - DI4
            CI3 = DI3 + DI4
            CH_[oCH+I+s1CH+K*s2CH-1] = CC_[oCC+I+K*s1CC+s2CC-1] + CR2 + CR3
            CH_[oCH+I+s1CH+K*s2CH] = CC_[oCC+I+K*s1CC+s2CC] + CI2 + CI3
            TR2 = CC_[oCC+I+K*s1CC+s2CC-1] + TR11*CR2 + TR12*CR3
            TI2 = CC_[oCC+I+K*s1CC+s2CC] + TR11*CI2 + TR12*CI3
            TR3 = CC_[oCC+I+K*s1CC+s2CC-1] + TR12*CR2 + TR11*CR3
            TI3 = CC_[oCC+I+K*s1CC+s2CC] + TR12*CI2 + TR11*CI3
            TR5 = TI11*CR5 + TI12*CR4
            TI5 = TI11*CI5 + TI12*CI4
            TR4 = TI12*CR5 - TI11*CR4
            TI4 = TI12*CI5 - TI11*CI4
            CH_[oCH+I+3*s1CH+K*s2CH-1] = TR2 + TR5
            CH_[oCH+IC+2*s1CH+K*s2CH-1] = TR2 - TR5
            CH_[oCH+I+3*s1CH+K*s2CH] = TI2 + TI5
            CH_[oCH+IC+2*s1CH+K*s2CH] = TI5 - TI2
            CH_[oCH+I+5*s1CH+K*s2CH-1] = TR3 + TR4
            CH_[oCH+IC+4*s1CH+K*s2CH-1] = TR3 - TR4
            CH_[oCH+I+5*s1CH+K*s2CH] = TI3 + TI4
            CH_[oCH+IC+4*s1CH+K*s2CH] = TI4 - TI3
    return
