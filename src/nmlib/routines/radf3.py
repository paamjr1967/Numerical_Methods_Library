from .._rt import _idiv

def radf3(_IDO, _L1, _CC, _CH, _WA1, _WA2):
    """Calculate the fast Fourier transform of subvectors of length three."""
    IDO = _IDO[0][_IDO[1]]
    L1 = _L1[0][_L1[1]]
    TAUR = TAUI = CR2 = DR2 = DI2 = DR3 = DI3 = CI2 = TR2 = TI2 = TR3 = TI3 = 0.0
    K = IDP2 = I = IC = 0
    CC_, oCC_ = _CC
    s1CC = IDO
    s2CC = s1CC*L1
    oCC = oCC_ - s1CC - s2CC - 1
    CH_, oCH_ = _CH
    s1CH = IDO
    s2CH = s1CH*3
    oCH = oCH_ - s1CH - s2CH - 1
    WA1_, oWA1_ = _WA1
    oWA1 = oWA1_ - 1
    WA2_, oWA2_ = _WA2
    oWA2 = oWA2_ - 1
    TAUR = -0.5
    TAUI = 0.8660254037844386
    for K in range(1, L1 + 1):
        CR2 = CC_[oCC+K*s1CC+2*s2CC+1] + CC_[oCC+K*s1CC+3*s2CC+1]
        CH_[oCH+s1CH+K*s2CH+1] = CC_[oCC+K*s1CC+s2CC+1] + CR2
        CH_[oCH+3*s1CH+K*s2CH+1] = TAUI*(CC_[oCC+K*s1CC+3*s2CC+1] - CC_[oCC+K*s1CC+2*s2CC+1])
        CH_[oCH+IDO+2*s1CH+K*s2CH] = CC_[oCC+K*s1CC+s2CC+1] + TAUR*CR2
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
                CR2 = DR2 + DR3
                CI2 = DI2 + DI3
                CH_[oCH+I+s1CH+K*s2CH-1] = CC_[oCC+I+K*s1CC+s2CC-1] + CR2
                CH_[oCH+I+s1CH+K*s2CH] = CC_[oCC+I+K*s1CC+s2CC] + CI2
                TR2 = CC_[oCC+I+K*s1CC+s2CC-1] + TAUR*CR2
                TI2 = CC_[oCC+I+K*s1CC+s2CC] + TAUR*CI2
                TR3 = TAUI*(DI2 - DI3)
                TI3 = TAUI*(DR3 - DR2)
                CH_[oCH+I+3*s1CH+K*s2CH-1] = TR2 + TR3
                CH_[oCH+IC+2*s1CH+K*s2CH-1] = TR2 - TR3
                CH_[oCH+I+3*s1CH+K*s2CH] = TI2 + TI3
                CH_[oCH+IC+2*s1CH+K*s2CH] = TI3 - TI2
        return
    for K in range(1, L1 + 1):
        for I in range(3, IDO + 1, 2):
            IC = IDP2 - I
            DR2 = WA1_[oWA1+I-2]*CC_[oCC+I+K*s1CC+2*s2CC-1] + WA1_[oWA1+I-1]*CC_[oCC+I+K*s1CC+2*s2CC]
            DI2 = WA1_[oWA1+I-2]*CC_[oCC+I+K*s1CC+2*s2CC] - WA1_[oWA1+I-1]*CC_[oCC+I+K*s1CC+2*s2CC-1]
            DR3 = WA2_[oWA2+I-2]*CC_[oCC+I+K*s1CC+3*s2CC-1] + WA2_[oWA2+I-1]*CC_[oCC+I+K*s1CC+3*s2CC]
            DI3 = WA2_[oWA2+I-2]*CC_[oCC+I+K*s1CC+3*s2CC] - WA2_[oWA2+I-1]*CC_[oCC+I+K*s1CC+3*s2CC-1]
            CR2 = DR2 + DR3
            CI2 = DI2 + DI3
            CH_[oCH+I+s1CH+K*s2CH-1] = CC_[oCC+I+K*s1CC+s2CC-1] + CR2
            CH_[oCH+I+s1CH+K*s2CH] = CC_[oCC+I+K*s1CC+s2CC] + CI2
            TR2 = CC_[oCC+I+K*s1CC+s2CC-1] + TAUR*CR2
            TI2 = CC_[oCC+I+K*s1CC+s2CC] + TAUR*CI2
            TR3 = TAUI*(DI2 - DI3)
            TI3 = TAUI*(DR3 - DR2)
            CH_[oCH+I+3*s1CH+K*s2CH-1] = TR2 + TR3
            CH_[oCH+IC+2*s1CH+K*s2CH-1] = TR2 - TR3
            CH_[oCH+I+3*s1CH+K*s2CH] = TI2 + TI3
            CH_[oCH+IC+2*s1CH+K*s2CH] = TI3 - TI2
    return
