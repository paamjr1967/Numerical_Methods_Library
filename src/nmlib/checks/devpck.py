from .._rt import _io
from ..routines.d1mach import d1mach
from ..routines.dpchfd import dpchfd
from ..routines.dpchfe import dpchfe

NE = 51
NMAX = 10
NX = 4
NY = 6
ZERO = 0.0

def devpck(_LOUT, _KPRINT, _X, _Y, _F, _FX, _FY, _XE, _YE, _FE, _DE, _FE2, _FAIL):
    """Test usage of increment argument in DPCHFD and DPCHFE for DPCHQ1."""
    LOUT = _LOUT[0][_LOUT[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    FAIL_, oFAIL = _FAIL
    IER2_ = [0]
    IERR_ = [0]
    SKIP_ = [False]
    I = INC = J = K = NERR = 0
    FAILD = FAILE = FAILOC = False
    DERMAX = DERR = DTRUE = DX = FDIFF = FDIFMX = FERMAX = FERR = FTRUE = MACHEP = TOL = PDERMX = 0.0
    PDIFMX = PFERMX = AX = AY = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    F_, oF_ = _F
    oF = oF_ - 11
    FX_, oFX_ = _FX
    oFX = oFX_ - 11
    FY_, oFY_ = _FY
    oFY = oFY_ - 11
    XE_, oXE_ = _XE
    oXE = oXE_ - 1
    YE_, oYE_ = _YE
    oYE = oYE_ - 1
    FE_, oFE_ = _FE
    oFE = oFE_ - 1
    DE_, oDE_ = _DE
    oDE = oDE_ - 1
    FE2_, oFE2_ = _FE2
    oFE2 = oFE2_ - 1
    def FCN(AX_f, AY_f): return AX_f*(AY_f*AY_f)*(AX_f*AX_f + 1.0)
    def DFDX(AX_f, AY_f): return AY_f*AY_f*(3.0*AX_f*AX_f + 1.0)
    def DFDY(AX_f, AY_f): return 2.0*AX_f*AY_f*(AX_f*AX_f + 1.0)
    MACHEP = d1mach(([4], 0))
    TOL = 25.0*MACHEP
    FAIL_[oFAIL] = False
    for I in range(1, NX):
        X_[oX+I] = 0.25*I
    X_[oX+NX] = 1.0
    for J in range(1, NY + 1):
        Y_[oY+J] = 0.5*J - 1.25
        for I in range(1, NX + 1):
            F_[oF+I+J*10] = FCN(X_[oX+I], Y_[oY+J])
            FX_[oFX+I+J*10] = DFDX(X_[oX+I], Y_[oY+J])
            FY_[oFY+I+J*10] = DFDY(X_[oX+I], Y_[oY+J])
    DX = 1.0/(NE - 1)
    for K in range(1, NE):
        XE_[oXE+K] = DX*(K - 1)
        YE_[oYE+K] = 4.0*XE_[oXE+K] - 2.0
    XE_[oXE+NE] = 1.0
    YE_[oYE+NE] = 2.0
    if KPRINT >= 3:
        _io.write(LOUT, "'1'//10X,'TEST DPCHFE AND DPCHFD'", [])
    if KPRINT >= 2:
        _io.write(LOUT, "//10X,'DEVPCK RESULTS'/10X,'--------------'", [])
    NERR = 0
    INC = 1
    SKIP_[0] = False
    for J in range(1, NY + 1):
        dpchfd(([NX], 0), _X, (F_, oF+J*10+1), (FX_, oFX+J*10+1), ([INC], 0), (SKIP_, 0), ([NE], 0), _XE, _FE, _DE, (IERR_, 0))
        if KPRINT >= 3:
            _io.write(LOUT, "//20X,'DPCHFD INCREMENT TEST -- INCFD = ',I2                      /15X,'ON ',A1,'-LINE ',I2,',  ',A1,' =',F8.4,                        '  --  IERR =',I3", [INC, 'J', J, 'Y', Y_[oY+J], IERR_[0]])
        if not IERR_[0] < 0:
            if KPRINT > 3:
                _io.write(LOUT, "/3X,A1,'E',10X,'F',8X,'FE',9X,'DIFF',                                        13X,'D',8X,'DE',9X,'DIFF'", ['X'])
            dpchfe(([NX], 0), _X, (F_, oF+J*10+1), (FX_, oFX+J*10+1), ([INC], 0), (SKIP_, 0), ([NE], 0), _XE, _FE2, (IER2_, 0))
            for K in range(1, NE + 1):
                FTRUE = FCN(XE_[oXE+K], Y_[oY+J])
                FERR = FE_[oFE+K] - FTRUE
                DTRUE = DFDX(XE_[oXE+K], Y_[oY+J])
                DERR = DE_[oDE+K] - DTRUE
                if KPRINT > 3:
                    _io.write(LOUT, 'F7.2,2(2X,2F10.5,1P,D15.5,0P)', [XE_[oXE+K], FTRUE, FE_[oFE+K], FERR, DTRUE, DE_[oDE+K], DERR])
                if K == 1:
                    FERMAX = abs(FERR)
                    PFERMX = XE_[oXE+1]
                    DERMAX = abs(DERR)
                    PDERMX = XE_[oXE+1]
                    FDIFMX = abs(FE2_[oFE2+1] - FE_[oFE+1])
                    PDIFMX = XE_[oXE+1]
                else:
                    FERR = abs(FERR)
                    if FERR > FERMAX:
                        FERMAX = FERR
                        PFERMX = XE_[oXE+K]
                    DERR = abs(DERR)
                    if DERR > DERMAX:
                        DERMAX = DERR
                        PDERMX = XE_[oXE+K]
                    FDIFF = abs(FE2_[oFE2+K] - FE_[oFE+K])
                    if FDIFF > FDIFMX:
                        FDIFMX = FDIFF
                        PDIFMX = XE_[oXE+K]
            FAILD = FERMAX > TOL or DERMAX > TOL
            FAILE = FDIFMX != ZERO
            FAILOC = FAILD or FAILE or IERR_[0] != 13 or IER2_[0] != IERR_[0]
            if FAILOC and KPRINT >= 2:
                _io.write(LOUT, "/' ***** DPCHFD AND/OR DPCHFE FAILED ON ',A1,'-LINE ',I1,                              ',  ',A1,' =',F8.4", ['J', J, 'Y', Y_[oY+J]])
            if KPRINT >= 3 or FAILD and KPRINT == 2:
                _io.write(LOUT, "/19X,'  MAXIMUM ERROR IN FUNCTION =',1P,                                                     1P,D13.5,0P,' (AT',F6.2,'),'           /33X,    'IN DERIVATIVE =',1P,D13.5,0P,' (AT',F6.2,').'", [FERMAX, PFERMX, DERMAX, PDERMX])
            if FAILD and KPRINT >= 2:
                _io.write(LOUT, "'  *** BOTH SHOULD BE .LE. TOL =',1P,D12.5,' ***'", [TOL])
            if KPRINT >= 3 or FAILE and KPRINT == 2:
                _io.write(LOUT, "'  MAXIMUM DIFFERENCE BETWEEN DPCHFE AND DPCHFD =',                                         1P,D13.5,0P,' (AT',F6.2,').'", [FDIFMX, PDIFMX])
            if IERR_[0] != 13 and KPRINT >= 2:
                _io.write(LOUT, "/'  DPCHF',A1,' RETURNED IERR = ',I2,' INSTEAD OF ',I2", ['D', IERR_[0], 13])
            if IER2_[0] != IERR_[0] and KPRINT >= 2:
                _io.write(LOUT, "/'  DPCHF',A1,' RETURNED IERR = ',I2,' INSTEAD OF ',I2", ['E', IER2_[0], IERR_[0]])
        else:
            FAILOC = True
            if KPRINT >= 2:
                _io.write(LOUT, "//' ***** ERROR ***** DPCHFD RETURNED IERR =',I5//", [IERR_[0]])
        if FAILOC:
            NERR = NERR + 1
        FAIL_[oFAIL] = FAIL_[oFAIL] or FAILOC
    if KPRINT >= 2:
        if NERR > 0:
            _io.write(LOUT, "//' ***** ERROR ***** DPCHFD AND/OR DPCHFE FAILED ON',I2,                                 1X, A1,'-LINES.'//", [NERR, 'J'])
        else:
            _io.write(LOUT, "/' DPCHFD AND DPCHFE OK ON ',A1,'-LINES.'", ['J'])
    NERR = 0
    INC = NMAX
    SKIP_[0] = False
    for I in range(1, NX + 1):
        dpchfd(([NY], 0), _Y, (F_, oF+I+10), (FY_, oFY+I+10), ([INC], 0), (SKIP_, 0), ([NE], 0), _YE, _FE, _DE, (IERR_, 0))
        if KPRINT >= 3:
            _io.write(LOUT, "//20X,'DPCHFD INCREMENT TEST -- INCFD = ',I2                      /15X,'ON ',A1,'-LINE ',I2,',  ',A1,' =',F8.4,                        '  --  IERR =',I3", [INC, 'I', I, 'X', X_[oX+I], IERR_[0]])
        if not IERR_[0] < 0:
            if KPRINT > 3:
                _io.write(LOUT, "/3X,A1,'E',10X,'F',8X,'FE',9X,'DIFF',                                        13X,'D',8X,'DE',9X,'DIFF'", ['Y'])
            dpchfe(([NY], 0), _Y, (F_, oF+I+10), (FY_, oFY+I+10), ([INC], 0), (SKIP_, 0), ([NE], 0), _YE, _FE2, (IER2_, 0))
            for K in range(1, NE + 1):
                FTRUE = FCN(X_[oX+I], YE_[oYE+K])
                FERR = FE_[oFE+K] - FTRUE
                DTRUE = DFDY(X_[oX+I], YE_[oYE+K])
                DERR = DE_[oDE+K] - DTRUE
                if KPRINT > 3:
                    _io.write(LOUT, 'F7.2,2(2X,2F10.5,1P,D15.5,0P)', [YE_[oYE+K], FTRUE, FE_[oFE+K], FERR, DTRUE, DE_[oDE+K], DERR])
                if K == 1:
                    FERMAX = abs(FERR)
                    PFERMX = YE_[oYE+1]
                    DERMAX = abs(DERR)
                    PDERMX = YE_[oYE+1]
                    FDIFMX = abs(FE2_[oFE2+1] - FE_[oFE+1])
                    PDIFMX = YE_[oYE+1]
                else:
                    FERR = abs(FERR)
                    if FERR > FERMAX:
                        FERMAX = FERR
                        PFERMX = YE_[oYE+K]
                    DERR = abs(DERR)
                    if DERR > DERMAX:
                        DERMAX = DERR
                        PDERMX = YE_[oYE+K]
                    FDIFF = abs(FE2_[oFE2+K] - FE_[oFE+K])
                    if FDIFF > FDIFMX:
                        FDIFMX = FDIFF
                        PDIFMX = YE_[oYE+K]
            FAILD = FERMAX > TOL or DERMAX > TOL
            FAILE = FDIFMX != ZERO
            FAILOC = FAILD or FAILE or IERR_[0] != 20 or IER2_[0] != IERR_[0]
            if FAILOC and KPRINT >= 2:
                _io.write(LOUT, "/' ***** DPCHFD AND/OR DPCHFE FAILED ON ',A1,'-LINE ',I1,                              ',  ',A1,' =',F8.4", ['I', I, 'X', X_[oX+I]])
            if KPRINT >= 3 or FAILD and KPRINT == 2:
                _io.write(LOUT, "/19X,'  MAXIMUM ERROR IN FUNCTION =',1P,                                                     1P,D13.5,0P,' (AT',F6.2,'),'           /33X,    'IN DERIVATIVE =',1P,D13.5,0P,' (AT',F6.2,').'", [FERMAX, PFERMX, DERMAX, PDERMX])
            if FAILD and KPRINT >= 2:
                _io.write(LOUT, "'  *** BOTH SHOULD BE .LE. TOL =',1P,D12.5,' ***'", [TOL])
            if KPRINT >= 3 or FAILE and KPRINT == 2:
                _io.write(LOUT, "'  MAXIMUM DIFFERENCE BETWEEN DPCHFE AND DPCHFD =',                                         1P,D13.5,0P,' (AT',F6.2,').'", [FDIFMX, PDIFMX])
            if IERR_[0] != 20 and KPRINT >= 2:
                _io.write(LOUT, "/'  DPCHF',A1,' RETURNED IERR = ',I2,' INSTEAD OF ',I2", ['D', IERR_[0], 20])
            if IER2_[0] != IERR_[0] and KPRINT >= 2:
                _io.write(LOUT, "/'  DPCHF',A1,' RETURNED IERR = ',I2,' INSTEAD OF ',I2", ['E', IER2_[0], IERR_[0]])
        else:
            FAILOC = True
            if KPRINT >= 2:
                _io.write(LOUT, "//' ***** ERROR ***** DPCHFD RETURNED IERR =',I5//", [IERR_[0]])
        if FAILOC:
            NERR = NERR + 1
        FAIL_[oFAIL] = FAIL_[oFAIL] or FAILOC
    if KPRINT >= 2:
        if NERR > 0:
            _io.write(LOUT, "//' ***** ERROR ***** DPCHFD AND/OR DPCHFE FAILED ON',I2,                                 1X, A1,'-LINES.'//", [NERR, 'I'])
        else:
            _io.write(LOUT, "/' DPCHFD AND DPCHFE OK ON ',A1,'-LINES.'", ['I'])
    return
