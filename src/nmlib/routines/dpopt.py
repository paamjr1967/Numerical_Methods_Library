from .d1mach import d1mach
from .xermsg import xermsg

def dpopt(_PRGOPT, _MRELAS, _NVARS, _INFO, _CSC, _IBASIS, _ROPT, _INTOPT, _LOPT):
    """Subsidiary to DSPLP"""
    MRELAS = _MRELAS[0][_MRELAS[1]]
    NVARS = _NVARS[0][_NVARS[1]]
    INFO_, oINFO = _INFO
    ABIG = ASMALL = COSTSC = EPS = ONE = TOLLS = TUNE = ZERO = TOLABS = 0.0
    CONTIN = USRBAS = SIZEUP = SAVEDT = COLSCP = CSTSCP = MINPRB = STPEDG = False
    IOPT = IPAGEF = ISAVE = ITBRC = MXITLP = KPRINT = IDG = NPP = LPRG = LAST = IADBIG = ICTMAX = 0
    ICTOPT = NEXT = NERR = KEY = LDS = I = N20043 = J = N20053 = N20096 = ITEST = 0
    PRGOPT_, oPRGOPT_ = _PRGOPT
    oPRGOPT = oPRGOPT_ - 1
    CSC_, oCSC_ = _CSC
    oCSC = oCSC_ - 1
    IBASIS_, oIBASIS_ = _IBASIS
    oIBASIS = oIBASIS_ - 1
    ROPT_, oROPT_ = _ROPT
    oROPT = oROPT_ - 1
    INTOPT_, oINTOPT_ = _INTOPT
    oINTOPT = oINTOPT_ - 1
    LOPT_, oLOPT_ = _LOPT
    oLOPT = oLOPT_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IOPT = 1
            ZERO = 0.0
            ONE = 1.0
            _p1 = 30001
            continue
        if _p1 == 20002:
            _p1 = 30002
            continue
        if _p1 == 30001:
            CONTIN = False
            USRBAS = False
            SIZEUP = False
            SAVEDT = False
            COLSCP = False
            CSTSCP = False
            MINPRB = True
            STPEDG = True
            EPS = d1mach(([4], 0))
            TOLLS = d1mach(([4], 0))
            TUNE = ONE
            TOLABS = ZERO
            IPAGEF = 1
            ISAVE = 2
            ITBRC = 10
            MXITLP = 3*(NVARS + MRELAS)
            KPRINT = 0
            IDG = -4
            NPP = NVARS
            LPRG = 0
            LAST = 1
            IADBIG = 10000
            ICTMAX = 1000
            ICTOPT = 0
            while True:
                NEXT = int(PRGOPT_[oPRGOPT+LAST])
                if NEXT <= 0 or NEXT > IADBIG:
                    NERR = 14
                    xermsg((['SLATEC'], 0), (['DPOPT'], 0), (['IN DSPLP, THE USER OPTION ARRAY HAS UNDEFINED DATA.'], 0), ([NERR], 0), ([IOPT], 0))
                    INFO_[oINFO] = -NERR
                    return
                if NEXT != 1:
                    _p2 = 0
                    while True:
                        if _p2 == 0:
                            if ICTOPT > ICTMAX:
                                NERR = 15
                                xermsg((['SLATEC'], 0), (['DPOPT'], 0), (['IN DSPLP, OPTION ARRAY PROCESSING IS CYCLING.'], 0), ([NERR], 0), ([IOPT], 0))
                                INFO_[oINFO] = -NERR
                                return
                            KEY = int(PRGOPT_[oPRGOPT+LAST+1])
                            if KEY == 50:
                                MINPRB = PRGOPT_[oPRGOPT+LAST+2] == ZERO
                                LDS = 3
                            else:
                                if KEY == 51:
                                    KPRINT = int(PRGOPT_[oPRGOPT+LAST+2])
                                    LDS = 3
                                    _p2 = 20009
                                    continue
                                if KEY == 52:
                                    if PRGOPT_[oPRGOPT+LAST+2] != ZERO:
                                        IDG = int(PRGOPT_[oPRGOPT+LAST+3])
                                    LDS = 4
                                    _p2 = 20009
                                    continue
                                if KEY == 53:
                                    LDS = 5
                                    _p2 = 20009
                                    continue
                                if KEY == 54:
                                    if PRGOPT_[oPRGOPT+LAST+2] != ZERO:
                                        IPAGEF = int(PRGOPT_[oPRGOPT+LAST+3])
                                    LDS = 4
                                    _p2 = 20009
                                    continue
                                if KEY == 55:
                                    CONTIN = PRGOPT_[oPRGOPT+LAST+2] != ZERO
                                    LDS = 3
                                    _p2 = 20009
                                    continue
                                if KEY == 56:
                                    if PRGOPT_[oPRGOPT+LAST+2] != ZERO:
                                        ISAVE = int(PRGOPT_[oPRGOPT+LAST+3])
                                    LDS = 4
                                    _p2 = 20009
                                    continue
                                if KEY == 57:
                                    SAVEDT = PRGOPT_[oPRGOPT+LAST+2] != ZERO
                                    LDS = 3
                                    _p2 = 20009
                                    continue
                                if KEY == 58:
                                    if PRGOPT_[oPRGOPT+LAST+2] != ZERO:
                                        MXITLP = int(PRGOPT_[oPRGOPT+LAST+3])
                                    LDS = 4
                                    _p2 = 20009
                                    continue
                                if KEY == 59:
                                    USRBAS = PRGOPT_[oPRGOPT+LAST+2] != ZERO
                                    if USRBAS:
                                        _p3 = 0
                                        while True:
                                            if _p3 == 0:
                                                I = 1
                                                N20043 = MRELAS
                                                _p3 = 20044
                                                continue
                                            if _p3 == 20043:
                                                I = I + 1
                                                _p3 = 20044
                                            if _p3 == 20044:
                                                if not N20043 - I < 0:
                                                    IBASIS_[oIBASIS+I] = int(PRGOPT_[oPRGOPT+LAST + 2 + I])
                                                    _p3 = 20043
                                                    continue
                                            break
                                    LDS = MRELAS + 3
                                    _p2 = 20009
                                    continue
                                if KEY == 60:
                                    COLSCP = PRGOPT_[oPRGOPT+LAST+2] != ZERO
                                    if COLSCP:
                                        _p4 = 0
                                        while True:
                                            if _p4 == 0:
                                                J = 1
                                                N20053 = NVARS
                                                _p4 = 20054
                                                continue
                                            if _p4 == 20053:
                                                J = J + 1
                                                _p4 = 20054
                                            if _p4 == 20054:
                                                if not N20053 - J < 0:
                                                    CSC_[oCSC+J] = abs(PRGOPT_[oPRGOPT+LAST + 2 + J])
                                                    _p4 = 20053
                                                    continue
                                            break
                                    LDS = NVARS + 3
                                    _p2 = 20009
                                    continue
                                if KEY == 61:
                                    CSTSCP = PRGOPT_[oPRGOPT+LAST+2] != ZERO
                                    if CSTSCP:
                                        COSTSC = PRGOPT_[oPRGOPT+LAST+3]
                                    LDS = 4
                                    _p2 = 20009
                                    continue
                                if KEY == 62:
                                    SIZEUP = PRGOPT_[oPRGOPT+LAST+2] != ZERO
                                    if SIZEUP:
                                        ASMALL = PRGOPT_[oPRGOPT+LAST+3]
                                        ABIG = PRGOPT_[oPRGOPT+LAST+4]
                                    LDS = 5
                                    _p2 = 20009
                                    continue
                                if KEY == 63:
                                    if PRGOPT_[oPRGOPT+LAST+2] != ZERO:
                                        TOLLS = max(EPS, PRGOPT_[oPRGOPT+LAST+3])
                                    LDS = 4
                                    _p2 = 20009
                                    continue
                                if KEY == 64:
                                    STPEDG = PRGOPT_[oPRGOPT+LAST+2] == ZERO
                                    LDS = 3
                                    _p2 = 20009
                                    continue
                                if KEY == 65:
                                    if PRGOPT_[oPRGOPT+LAST+2] != ZERO:
                                        ITBRC = int(max(ONE, PRGOPT_[oPRGOPT+LAST+3]))
                                    LDS = 4
                                    _p2 = 20009
                                    continue
                                if KEY == 66:
                                    if PRGOPT_[oPRGOPT+LAST+2] != ZERO:
                                        NPP = int(max(PRGOPT_[oPRGOPT+LAST+3], ONE))
                                        NPP = min(NPP, NVARS)
                                    LDS = 4
                                    _p2 = 20009
                                    continue
                                if KEY == 67:
                                    if PRGOPT_[oPRGOPT+LAST+2] != ZERO:
                                        TUNE = abs(PRGOPT_[oPRGOPT+LAST+3])
                                    LDS = 4
                                    _p2 = 20009
                                    continue
                                if KEY == 68:
                                    LDS = 6
                                    _p2 = 20009
                                    continue
                                if KEY == 69:
                                    if PRGOPT_[oPRGOPT+LAST+2] != ZERO:
                                        TOLABS = PRGOPT_[oPRGOPT+LAST+3]
                                    LDS = 4
                                    _p2 = 20009
                                    continue
                            _p2 = 20009
                        if _p2 == 20009:
                            ICTOPT = ICTOPT + 1
                            LAST = NEXT
                            LPRG = LPRG + LDS
                            _j = 20004
                            break
                        break
                    if _j:
                        _j = 0; continue
                break
            _p1 = 20002
            continue
        if _p1 == 30002:
            if USRBAS:
                _p5 = 0
                while True:
                    if _p5 == 0:
                        I = 1
                        N20096 = MRELAS
                        _p5 = 20097
                        continue
                    if _p5 == 20096:
                        I = I + 1
                        _p5 = 20097
                    if _p5 == 20097:
                        if not N20096 - I < 0:
                            ITEST = IBASIS_[oIBASIS+I]
                            if ITEST <= 0 or ITEST > NVARS + MRELAS:
                                NERR = 16
                                xermsg((['SLATEC'], 0), (['DPOPT'], 0), (['IN DSPLP, AN INDEX OF USER-SUPPLIED BASIS IS OUT OF RANGE.'], 0), ([NERR], 0), ([IOPT], 0))
                                INFO_[oINFO] = -NERR
                                return
                            _p5 = 20096
                            continue
                    break
            if SIZEUP:
                if ASMALL <= ZERO or ABIG < ASMALL:
                    NERR = 17
                    xermsg((['SLATEC'], 0), (['DPOPT'], 0), (['IN DSPLP, SIZE PARAMETERS FOR MATRIX MUST BE SMALLEST AND ' + 'LARGEST MAGNITUDES OF NONZERO ENTRIES.'], 0), ([NERR], 0), ([IOPT], 0))
                    INFO_[oINFO] = -NERR
                    return
            if not MXITLP <= 0:
                if not (ISAVE <= 0 or IPAGEF <= 0 or ISAVE == IPAGEF):
                    LOPT_[oLOPT+1] = CONTIN
                    LOPT_[oLOPT+2] = USRBAS
                    LOPT_[oLOPT+3] = SIZEUP
                    LOPT_[oLOPT+4] = SAVEDT
                    LOPT_[oLOPT+5] = COLSCP
                    LOPT_[oLOPT+6] = CSTSCP
                    LOPT_[oLOPT+7] = MINPRB
                    LOPT_[oLOPT+8] = STPEDG
                    INTOPT_[oINTOPT+1] = IDG
                    INTOPT_[oINTOPT+2] = IPAGEF
                    INTOPT_[oINTOPT+3] = ISAVE
                    INTOPT_[oINTOPT+4] = MXITLP
                    INTOPT_[oINTOPT+5] = KPRINT
                    INTOPT_[oINTOPT+6] = ITBRC
                    INTOPT_[oINTOPT+7] = NPP
                    INTOPT_[oINTOPT+8] = LPRG
                    ROPT_[oROPT+1] = EPS
                    ROPT_[oROPT+2] = ASMALL
                    ROPT_[oROPT+3] = ABIG
                    ROPT_[oROPT+4] = COSTSC
                    ROPT_[oROPT+5] = TOLLS
                    ROPT_[oROPT+6] = TUNE
                    ROPT_[oROPT+7] = TOLABS
                    return
                NERR = 19
                xermsg((['SLATEC'], 0), (['DPOPT'], 0), (['IN DSPLP, FILE NUMBERS FOR SAVED DATA AND MATRIX PAGES ' + 'MUST BE POSITIVE AND NOT EQUAL.'], 0), ([NERR], 0), ([IOPT], 0))
                INFO_[oINFO] = -NERR
                return
            NERR = 18
            xermsg((['SLATEC'], 0), (['DPOPT'], 0), (['IN DSPLP, THE NUMBER OF REVISED SIMPLEX STEPS BETWEEN ' + 'CHECK-POINTS MUST BE POSITIVE.'], 0), ([NERR], 0), ([IOPT], 0))
            INFO_[oINFO] = -NERR
            return
        break
