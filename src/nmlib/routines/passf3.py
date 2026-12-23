from .._rt import _idiv

def passf3(_IDO, _L1, _CC, _CH, _WA1, _WA2):
    """Calculate the fast Fourier transform of subvectors of length three."""
    IDO = _IDO[0][_IDO[1]]
    L1 = _L1[0][_L1[1]]
    TAUR = TAUI = TR2 = CR2 = TI2 = CI2 = CR3 = CI3 = DR2 = DR3 = DI2 = DI3 = 0.0
    I = K = 0
    CC_, oCC_ = _CC
    s1CC = IDO
    s2CC = s1CC*3
    oCC = oCC_ - s1CC - s2CC - 1
    CH_, oCH_ = _CH
    s1CH = IDO
    s2CH = s1CH*L1
    oCH = oCH_ - s1CH - s2CH - 1
    WA1_, oWA1_ = _WA1
    oWA1 = oWA1_ - 1
    WA2_, oWA2_ = _WA2
    oWA2 = oWA2_ - 1
    TAUR = -0.5
    TAUI = -0.8660254037844386
    if IDO != 2:
        if _idiv(IDO, 2) < L1:
            for I in range(2, IDO + 1, 2):
                for K in range(1, L1 + 1):
                    TR2 = CC_[oCC+I+2*s1CC+K*s2CC-1] + CC_[oCC+I+3*s1CC+K*s2CC-1]
                    CR2 = CC_[oCC+I+s1CC+K*s2CC-1] + TAUR*TR2
                    CH_[oCH+I+K*s1CH+s2CH-1] = CC_[oCC+I+s1CC+K*s2CC-1] + TR2
                    TI2 = CC_[oCC+I+2*s1CC+K*s2CC] + CC_[oCC+I+3*s1CC+K*s2CC]
                    CI2 = CC_[oCC+I+s1CC+K*s2CC] + TAUR*TI2
                    CH_[oCH+I+K*s1CH+s2CH] = CC_[oCC+I+s1CC+K*s2CC] + TI2
                    CR3 = TAUI*(CC_[oCC+I+2*s1CC+K*s2CC-1] - CC_[oCC+I+3*s1CC+K*s2CC-1])
                    CI3 = TAUI*(CC_[oCC+I+2*s1CC+K*s2CC] - CC_[oCC+I+3*s1CC+K*s2CC])
                    DR2 = CR2 - CI3
                    DR3 = CR2 + CI3
                    DI2 = CI2 + CR3
                    DI3 = CI2 - CR3
                    CH_[oCH+I+K*s1CH+2*s2CH] = WA1_[oWA1+I-1]*DI2 - WA1_[oWA1+I]*DR2
                    CH_[oCH+I+K*s1CH+2*s2CH-1] = WA1_[oWA1+I-1]*DR2 + WA1_[oWA1+I]*DI2
                    CH_[oCH+I+K*s1CH+3*s2CH] = WA2_[oWA2+I-1]*DI3 - WA2_[oWA2+I]*DR3
                    CH_[oCH+I+K*s1CH+3*s2CH-1] = WA2_[oWA2+I-1]*DR3 + WA2_[oWA2+I]*DI3
            return
        for K in range(1, L1 + 1):
            for I in range(2, IDO + 1, 2):
                TR2 = CC_[oCC+I+2*s1CC+K*s2CC-1] + CC_[oCC+I+3*s1CC+K*s2CC-1]
                CR2 = CC_[oCC+I+s1CC+K*s2CC-1] + TAUR*TR2
                CH_[oCH+I+K*s1CH+s2CH-1] = CC_[oCC+I+s1CC+K*s2CC-1] + TR2
                TI2 = CC_[oCC+I+2*s1CC+K*s2CC] + CC_[oCC+I+3*s1CC+K*s2CC]
                CI2 = CC_[oCC+I+s1CC+K*s2CC] + TAUR*TI2
                CH_[oCH+I+K*s1CH+s2CH] = CC_[oCC+I+s1CC+K*s2CC] + TI2
                CR3 = TAUI*(CC_[oCC+I+2*s1CC+K*s2CC-1] - CC_[oCC+I+3*s1CC+K*s2CC-1])
                CI3 = TAUI*(CC_[oCC+I+2*s1CC+K*s2CC] - CC_[oCC+I+3*s1CC+K*s2CC])
                DR2 = CR2 - CI3
                DR3 = CR2 + CI3
                DI2 = CI2 + CR3
                DI3 = CI2 - CR3
                CH_[oCH+I+K*s1CH+2*s2CH] = WA1_[oWA1+I-1]*DI2 - WA1_[oWA1+I]*DR2
                CH_[oCH+I+K*s1CH+2*s2CH-1] = WA1_[oWA1+I-1]*DR2 + WA1_[oWA1+I]*DI2
                CH_[oCH+I+K*s1CH+3*s2CH] = WA2_[oWA2+I-1]*DI3 - WA2_[oWA2+I]*DR3
                CH_[oCH+I+K*s1CH+3*s2CH-1] = WA2_[oWA2+I-1]*DR3 + WA2_[oWA2+I]*DI3
        return
    for K in range(1, L1 + 1):
        TR2 = CC_[oCC+2*s1CC+K*s2CC+1] + CC_[oCC+3*s1CC+K*s2CC+1]
        CR2 = CC_[oCC+s1CC+K*s2CC+1] + TAUR*TR2
        CH_[oCH+K*s1CH+s2CH+1] = CC_[oCC+s1CC+K*s2CC+1] + TR2
        TI2 = CC_[oCC+2*s1CC+K*s2CC+2] + CC_[oCC+3*s1CC+K*s2CC+2]
        CI2 = CC_[oCC+s1CC+K*s2CC+2] + TAUR*TI2
        CH_[oCH+K*s1CH+s2CH+2] = CC_[oCC+s1CC+K*s2CC+2] + TI2
        CR3 = TAUI*(CC_[oCC+2*s1CC+K*s2CC+1] - CC_[oCC+3*s1CC+K*s2CC+1])
        CI3 = TAUI*(CC_[oCC+2*s1CC+K*s2CC+2] - CC_[oCC+3*s1CC+K*s2CC+2])
        CH_[oCH+K*s1CH+2*s2CH+1] = CR2 - CI3
        CH_[oCH+K*s1CH+3*s2CH+1] = CR2 + CI3
        CH_[oCH+K*s1CH+2*s2CH+2] = CI2 + CR3
        CH_[oCH+K*s1CH+3*s2CH+2] = CI2 - CR3
    return
