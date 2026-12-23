from .._rt import _idiv, atan, sin

def passf5(_IDO, _L1, _CC, _CH, _WA1, _WA2, _WA3, _WA4):
    """Calculate the fast Fourier transform of subvectors of length five."""
    IDO = _IDO[0][_IDO[1]]
    L1 = _L1[0][_L1[1]]
    PI = TR11 = TI11 = TR12 = TI12 = TI5 = TI2 = TI4 = TI3 = TR5 = TR2 = TR4 = 0.0
    TR3 = CR2 = CI2 = CR3 = CI3 = CR5 = CI5 = CR4 = CI4 = DR3 = DR4 = DI3 = 0.0
    DI4 = DR5 = DR2 = DI5 = DI2 = 0.0
    I = K = 0
    CC_, oCC_ = _CC
    s1CC = IDO
    s2CC = s1CC*5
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
    WA4_, oWA4_ = _WA4
    oWA4 = oWA4_ - 1
    PI = 4.0*atan(1.0)
    TR11 = sin(0.1*PI)
    TI11 = -sin(0.4*PI)
    TR12 = -sin(0.3*PI)
    TI12 = -sin(0.2*PI)
    if IDO != 2:
        if _idiv(IDO, 2) < L1:
            for I in range(2, IDO + 1, 2):
                for K in range(1, L1 + 1):
                    TI5 = CC_[oCC+I+2*s1CC+K*s2CC] - CC_[oCC+I+5*s1CC+K*s2CC]
                    TI2 = CC_[oCC+I+2*s1CC+K*s2CC] + CC_[oCC+I+5*s1CC+K*s2CC]
                    TI4 = CC_[oCC+I+3*s1CC+K*s2CC] - CC_[oCC+I+4*s1CC+K*s2CC]
                    TI3 = CC_[oCC+I+3*s1CC+K*s2CC] + CC_[oCC+I+4*s1CC+K*s2CC]
                    TR5 = CC_[oCC+I+2*s1CC+K*s2CC-1] - CC_[oCC+I+5*s1CC+K*s2CC-1]
                    TR2 = CC_[oCC+I+2*s1CC+K*s2CC-1] + CC_[oCC+I+5*s1CC+K*s2CC-1]
                    TR4 = CC_[oCC+I+3*s1CC+K*s2CC-1] - CC_[oCC+I+4*s1CC+K*s2CC-1]
                    TR3 = CC_[oCC+I+3*s1CC+K*s2CC-1] + CC_[oCC+I+4*s1CC+K*s2CC-1]
                    CH_[oCH+I+K*s1CH+s2CH-1] = CC_[oCC+I+s1CC+K*s2CC-1] + TR2 + TR3
                    CH_[oCH+I+K*s1CH+s2CH] = CC_[oCC+I+s1CC+K*s2CC] + TI2 + TI3
                    CR2 = CC_[oCC+I+s1CC+K*s2CC-1] + TR11*TR2 + TR12*TR3
                    CI2 = CC_[oCC+I+s1CC+K*s2CC] + TR11*TI2 + TR12*TI3
                    CR3 = CC_[oCC+I+s1CC+K*s2CC-1] + TR12*TR2 + TR11*TR3
                    CI3 = CC_[oCC+I+s1CC+K*s2CC] + TR12*TI2 + TR11*TI3
                    CR5 = TI11*TR5 + TI12*TR4
                    CI5 = TI11*TI5 + TI12*TI4
                    CR4 = TI12*TR5 - TI11*TR4
                    CI4 = TI12*TI5 - TI11*TI4
                    DR3 = CR3 - CI4
                    DR4 = CR3 + CI4
                    DI3 = CI3 + CR4
                    DI4 = CI3 - CR4
                    DR5 = CR2 + CI5
                    DR2 = CR2 - CI5
                    DI5 = CI2 - CR5
                    DI2 = CI2 + CR5
                    CH_[oCH+I+K*s1CH+2*s2CH-1] = WA1_[oWA1+I-1]*DR2 + WA1_[oWA1+I]*DI2
                    CH_[oCH+I+K*s1CH+2*s2CH] = WA1_[oWA1+I-1]*DI2 - WA1_[oWA1+I]*DR2
                    CH_[oCH+I+K*s1CH+3*s2CH-1] = WA2_[oWA2+I-1]*DR3 + WA2_[oWA2+I]*DI3
                    CH_[oCH+I+K*s1CH+3*s2CH] = WA2_[oWA2+I-1]*DI3 - WA2_[oWA2+I]*DR3
                    CH_[oCH+I+K*s1CH+4*s2CH-1] = WA3_[oWA3+I-1]*DR4 + WA3_[oWA3+I]*DI4
                    CH_[oCH+I+K*s1CH+4*s2CH] = WA3_[oWA3+I-1]*DI4 - WA3_[oWA3+I]*DR4
                    CH_[oCH+I+K*s1CH+5*s2CH-1] = WA4_[oWA4+I-1]*DR5 + WA4_[oWA4+I]*DI5
                    CH_[oCH+I+K*s1CH+5*s2CH] = WA4_[oWA4+I-1]*DI5 - WA4_[oWA4+I]*DR5
            return
        for K in range(1, L1 + 1):
            for I in range(2, IDO + 1, 2):
                TI5 = CC_[oCC+I+2*s1CC+K*s2CC] - CC_[oCC+I+5*s1CC+K*s2CC]
                TI2 = CC_[oCC+I+2*s1CC+K*s2CC] + CC_[oCC+I+5*s1CC+K*s2CC]
                TI4 = CC_[oCC+I+3*s1CC+K*s2CC] - CC_[oCC+I+4*s1CC+K*s2CC]
                TI3 = CC_[oCC+I+3*s1CC+K*s2CC] + CC_[oCC+I+4*s1CC+K*s2CC]
                TR5 = CC_[oCC+I+2*s1CC+K*s2CC-1] - CC_[oCC+I+5*s1CC+K*s2CC-1]
                TR2 = CC_[oCC+I+2*s1CC+K*s2CC-1] + CC_[oCC+I+5*s1CC+K*s2CC-1]
                TR4 = CC_[oCC+I+3*s1CC+K*s2CC-1] - CC_[oCC+I+4*s1CC+K*s2CC-1]
                TR3 = CC_[oCC+I+3*s1CC+K*s2CC-1] + CC_[oCC+I+4*s1CC+K*s2CC-1]
                CH_[oCH+I+K*s1CH+s2CH-1] = CC_[oCC+I+s1CC+K*s2CC-1] + TR2 + TR3
                CH_[oCH+I+K*s1CH+s2CH] = CC_[oCC+I+s1CC+K*s2CC] + TI2 + TI3
                CR2 = CC_[oCC+I+s1CC+K*s2CC-1] + TR11*TR2 + TR12*TR3
                CI2 = CC_[oCC+I+s1CC+K*s2CC] + TR11*TI2 + TR12*TI3
                CR3 = CC_[oCC+I+s1CC+K*s2CC-1] + TR12*TR2 + TR11*TR3
                CI3 = CC_[oCC+I+s1CC+K*s2CC] + TR12*TI2 + TR11*TI3
                CR5 = TI11*TR5 + TI12*TR4
                CI5 = TI11*TI5 + TI12*TI4
                CR4 = TI12*TR5 - TI11*TR4
                CI4 = TI12*TI5 - TI11*TI4
                DR3 = CR3 - CI4
                DR4 = CR3 + CI4
                DI3 = CI3 + CR4
                DI4 = CI3 - CR4
                DR5 = CR2 + CI5
                DR2 = CR2 - CI5
                DI5 = CI2 - CR5
                DI2 = CI2 + CR5
                CH_[oCH+I+K*s1CH+2*s2CH-1] = WA1_[oWA1+I-1]*DR2 + WA1_[oWA1+I]*DI2
                CH_[oCH+I+K*s1CH+2*s2CH] = WA1_[oWA1+I-1]*DI2 - WA1_[oWA1+I]*DR2
                CH_[oCH+I+K*s1CH+3*s2CH-1] = WA2_[oWA2+I-1]*DR3 + WA2_[oWA2+I]*DI3
                CH_[oCH+I+K*s1CH+3*s2CH] = WA2_[oWA2+I-1]*DI3 - WA2_[oWA2+I]*DR3
                CH_[oCH+I+K*s1CH+4*s2CH-1] = WA3_[oWA3+I-1]*DR4 + WA3_[oWA3+I]*DI4
                CH_[oCH+I+K*s1CH+4*s2CH] = WA3_[oWA3+I-1]*DI4 - WA3_[oWA3+I]*DR4
                CH_[oCH+I+K*s1CH+5*s2CH-1] = WA4_[oWA4+I-1]*DR5 + WA4_[oWA4+I]*DI5
                CH_[oCH+I+K*s1CH+5*s2CH] = WA4_[oWA4+I-1]*DI5 - WA4_[oWA4+I]*DR5
        return
    for K in range(1, L1 + 1):
        TI5 = CC_[oCC+2*s1CC+K*s2CC+2] - CC_[oCC+5*s1CC+K*s2CC+2]
        TI2 = CC_[oCC+2*s1CC+K*s2CC+2] + CC_[oCC+5*s1CC+K*s2CC+2]
        TI4 = CC_[oCC+3*s1CC+K*s2CC+2] - CC_[oCC+4*s1CC+K*s2CC+2]
        TI3 = CC_[oCC+3*s1CC+K*s2CC+2] + CC_[oCC+4*s1CC+K*s2CC+2]
        TR5 = CC_[oCC+2*s1CC+K*s2CC+1] - CC_[oCC+5*s1CC+K*s2CC+1]
        TR2 = CC_[oCC+2*s1CC+K*s2CC+1] + CC_[oCC+5*s1CC+K*s2CC+1]
        TR4 = CC_[oCC+3*s1CC+K*s2CC+1] - CC_[oCC+4*s1CC+K*s2CC+1]
        TR3 = CC_[oCC+3*s1CC+K*s2CC+1] + CC_[oCC+4*s1CC+K*s2CC+1]
        CH_[oCH+K*s1CH+s2CH+1] = CC_[oCC+s1CC+K*s2CC+1] + TR2 + TR3
        CH_[oCH+K*s1CH+s2CH+2] = CC_[oCC+s1CC+K*s2CC+2] + TI2 + TI3
        CR2 = CC_[oCC+s1CC+K*s2CC+1] + TR11*TR2 + TR12*TR3
        CI2 = CC_[oCC+s1CC+K*s2CC+2] + TR11*TI2 + TR12*TI3
        CR3 = CC_[oCC+s1CC+K*s2CC+1] + TR12*TR2 + TR11*TR3
        CI3 = CC_[oCC+s1CC+K*s2CC+2] + TR12*TI2 + TR11*TI3
        CR5 = TI11*TR5 + TI12*TR4
        CI5 = TI11*TI5 + TI12*TI4
        CR4 = TI12*TR5 - TI11*TR4
        CI4 = TI12*TI5 - TI11*TI4
        CH_[oCH+K*s1CH+2*s2CH+1] = CR2 - CI5
        CH_[oCH+K*s1CH+5*s2CH+1] = CR2 + CI5
        CH_[oCH+K*s1CH+2*s2CH+2] = CI2 + CR5
        CH_[oCH+K*s1CH+3*s2CH+2] = CI3 + CR4
        CH_[oCH+K*s1CH+3*s2CH+1] = CR3 - CI4
        CH_[oCH+K*s1CH+4*s2CH+1] = CR3 + CI4
        CH_[oCH+K*s1CH+4*s2CH+2] = CI3 - CR4
        CH_[oCH+K*s1CH+5*s2CH+2] = CI2 - CR5
    return
