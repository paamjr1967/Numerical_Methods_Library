from .xermsg import xermsg

ZERO_ = [0.0]

def fulmat(_I, _J, _AIJ, _INDCAT, _PRGOPT, _DATTRV, _IFLAG):
    """Subsidiary to SPLP"""
    I_, oI = _I
    J_, oJ = _J
    AIJ_, oAIJ = _AIJ
    INDCAT_, oINDCAT = _INDCAT
    LP = NEXT = NERR = LEVEL = KEY = 0
    PRGOPT_, oPRGOPT_ = _PRGOPT
    oPRGOPT = oPRGOPT_ - 1
    DATTRV_, oDATTRV_ = _DATTRV
    oDATTRV = oDATTRV_ - 1
    IFLAG_, oIFLAG_ = _IFLAG
    oIFLAG = oIFLAG_ - 1
    if IFLAG_[oIFLAG+1] == 1:
        ZERO_[0] = 0.0
        LP = 1
        while True:
            NEXT = int(PRGOPT_[oPRGOPT+LP])
            if NEXT <= 1:
                NERR = 29
                LEVEL = 1
                xermsg((['SLATEC'], 0), (['FULMAT'], 0), (['IN SPLP PACKAGE, ROW DIM., MRELAS, NVARS ARE MISSING FROM ' + 'PRGOPT.'], 0), ([NERR], 0), ([LEVEL], 0))
                IFLAG_[oIFLAG+1] = 3
                return
            KEY = int(PRGOPT_[oPRGOPT+LP+1])
            if KEY != 68:
                LP = NEXT
                continue
            if not PRGOPT_[oPRGOPT+LP+2] == ZERO_[0]:
                IFLAG_[oIFLAG+2] = 1
                IFLAG_[oIFLAG+3] = 1
                IFLAG_[oIFLAG+4] = int(PRGOPT_[oPRGOPT+LP+3])
                IFLAG_[oIFLAG+5] = int(PRGOPT_[oPRGOPT+LP+4])
                IFLAG_[oIFLAG+6] = int(PRGOPT_[oPRGOPT+LP+5])
                return
            LP = NEXT
            continue
    if not IFLAG_[oIFLAG+1] == 2:
        return
    while True:
        I_[oI] = IFLAG_[oIFLAG+2]
        J_[oJ] = IFLAG_[oIFLAG+3]
        if J_[oJ] > IFLAG_[oIFLAG+6]:
            IFLAG_[oIFLAG+1] = 3
            return
        if I_[oI] > IFLAG_[oIFLAG+5]:
            IFLAG_[oIFLAG+2] = 1
            IFLAG_[oIFLAG+3] = J_[oJ] + 1
            continue
        AIJ_[oAIJ] = DATTRV_[oDATTRV+IFLAG_[oIFLAG+4]*(J_[oJ] - 1) + I_[oI]]
        IFLAG_[oIFLAG+2] = I_[oI] + 1
        if not AIJ_[oAIJ] == ZERO_[0]:
            INDCAT_[oINDCAT] = 0
            return
        continue
