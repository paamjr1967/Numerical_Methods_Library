def dusrmt(_I, _J, _AIJ, _INDCAT, _PRGOPT, _DATTRV, _IFLAG):
    """Subsidiary to DSPLP"""
    I_, oI = _I
    J_, oJ = _J
    AIJ_, oAIJ = _AIJ
    INDCAT_, oINDCAT = _INDCAT
    L = 0
    PRGOPT_, oPRGOPT_ = _PRGOPT
    oPRGOPT = oPRGOPT_ - 1
    DATTRV_, oDATTRV_ = _DATTRV
    oDATTRV = oDATTRV_ - 1
    IFLAG_, oIFLAG_ = _IFLAG
    oIFLAG = oIFLAG_ - 1
    if IFLAG_[oIFLAG+1] == 1:
        if DATTRV_[oDATTRV+1] == 0.0:
            I_[oI] = 0
            J_[oJ] = 0
            IFLAG_[oIFLAG+1] = 3
        else:
            IFLAG_[oIFLAG+2] = int(-DATTRV_[oDATTRV+1])
            IFLAG_[oIFLAG+3] = int(DATTRV_[oDATTRV+2])
            IFLAG_[oIFLAG+4] = 3
        return
    else:
        J_[oJ] = IFLAG_[oIFLAG+2]
        I_[oI] = IFLAG_[oIFLAG+3]
        L = IFLAG_[oIFLAG+4]
        if I_[oI] == 0:
            IFLAG_[oIFLAG+1] = 3
            return
        elif I_[oI] < 0:
            J_[oJ] = -I_[oI]
            I_[oI] = int(DATTRV_[oDATTRV+L])
            L = L + 1
        AIJ_[oAIJ] = DATTRV_[oDATTRV+L]
        IFLAG_[oIFLAG+2] = J_[oJ]
        IFLAG_[oIFLAG+3] = int(DATTRV_[oDATTRV+L+1])
        IFLAG_[oIFLAG+4] = L + 2
        INDCAT_[oINDCAT] = 0
        return
    return
