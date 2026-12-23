from .._rt import _io, _pad, exp
from .comp import comp
from ..routines.pchic import pchic
from ..routines.pchim import pchim
from ..routines.pchsp import pchsp
from ..routines.r1mach import r1mach

DC5 = 0.0176950158
DC6 = -0.569579814
IC = [0, 0]
DM = [0.0, 0.380027352, 0.717253009, 0.582014161, 0.0, -0.568208031, -0.513501618, -0.0777910977, 
    -0.00245611117]
DS = [-0.0516830792, 0.571455855, 0.740530225, 0.763864934, 0.0192614386, -0.76532438, -0.728209035, 
    -0.0798445427, -0.0285983446]
X = [-2.2, -1.2, -1.0, -0.5, -0.01, 0.5, 1.0, 2.0, 2.2]

def pchqk3(_LUN, _KPRINT, _IPASS):
    """Test the PCHIP interpolators PCHIC, PCHIM, PCHSP."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IERR_ = [0]
    I = IFAIL = NBAD = NBADZ = 0
    ERR = TOL = TOLD = TOLZ = 0.0
    RESULT = '      '
    D = [0.0]*309
    DC = [0.0]*309
    F = [0.0]*309
    VC = [0.0]*302
    WK = [0.0]*318
    IFAIL = 0
    TOL = 10*r1mach(([4], 0))
    TOLD = max(1e-07, 10*TOL)
    TOLZ = 0.0
    if KPRINT >= 3:
        _io.write(LUN, "'1'//10X,'TEST PCHIP INTERPOLATORS'", [])
    if KPRINT >= 2:
        _io.write(LUN, "//10X,'PCHQK3 RESULTS'/10X,'--------------'", [])
    for I in range(1, 10):
        F[I-1] = exp(-X[I-1]**2)
    if KPRINT >= 3:
        _io.write(LUN, "// 5X,'DATA:'                                                      /39X,'---------- EXPECTED D-VALUES ----------'                    /12X,'X',9X,'F',18X,'DM',13X,'DC',13X,'DS'", [])
        for I in range(1, 5):
            _io.write(LUN, '5X,F10.2,1P,E15.5,4X,E15.5,15X,E15.5', [X[I-1], F[I-1], DM[I-1], DS[I-1]])
        _io.write(LUN, '5X,F10.2,1P,E15.5,4X,3E15.5', [X[4], F[4], DM[4], DC5, DS[4]])
        _io.write(LUN, '5X,F10.2,1P,E15.5,4X,3E15.5', [X[5], F[5], DM[5], DC6, DS[5]])
        for I in range(7, 10):
            _io.write(LUN, '5X,F10.2,1P,E15.5,4X,E15.5,15X,E15.5', [X[I-1], F[I-1], DM[I-1], DS[I-1]])
    if KPRINT >= 3:
        _io.write(LUN, "/5X,'PCH',A2,' TEST:'", ['IM'])
    pchim(([9], 0), (X, 0), (F, 0), (D, 0), ([1], 0), (IERR_, 0))
    if KPRINT >= 3:
        _io.write(LUN, "15X,'EXPECT  IERR =',I5", [1])
    if not comp((IERR_, 0), ([1], 0), _LUN, _KPRINT):
        IFAIL = IFAIL + 1
    else:
        if KPRINT >= 3:
            _io.write(LUN, "/9X,'I',7X,'X',9X,'D',13X,'ERR'", [])
        NBAD = 0
        NBADZ = 0
        for I in range(1, 10):
            RESULT = _pad('  OK', 6)
            if DM[I-1] == 0.0:
                ERR = abs(D[I-1])
                if ERR > TOLZ:
                    NBADZ = NBADZ + 1
                    RESULT = _pad('**BADZ', 6)
            else:
                ERR = abs((D[I-1] - DM[I-1])/DM[I-1])
                if ERR > TOLD:
                    NBAD = NBAD + 1
                    RESULT = _pad('**BAD', 6)
            if KPRINT >= 3:
                _io.write(LUN, '5X,I5,F10.2,1P,2E15.5,2X,A', [I, X[I-1], D[I-1], ERR, RESULT])
        if NBADZ != 0 or NBAD != 0:
            IFAIL = IFAIL + 1
            if NBADZ != 0 and KPRINT >= 2:
                _io.write(LUN, "/'    **',I5,'  PCHIM RESULTS FAILED TO BE EXACTLY ZERO.'", [NBAD])
            if NBAD != 0 and KPRINT >= 2:
                _io.write(LUN, "/'    **',I5,'  PCH',A2,' RESULTS FAILED TOLERANCE TEST.',                     '  TOL =',1P,E10.3", [NBAD, 'IM', TOLD])
        else:
            if KPRINT >= 2:
                _io.write(LUN, "/5X,'  ALL  PCH',A2,' RESULTS OK.'", ['IM'])
    if KPRINT >= 3:
        _io.write(LUN, "/5X,'PCH',A2,' TEST:'", ['IC'])
    pchic((IC, 0), (VC, 0), ([0.0], 0), ([9], 0), (X, 0), (F, 0), (DC, 0), ([1], 0), (WK, 0), ([18], 0), (IERR_, 0))
    if KPRINT >= 3:
        _io.write(LUN, "15X,'EXPECT  IERR =',I5", [0])
    if not comp((IERR_, 0), ([0], 0), _LUN, _KPRINT):
        IFAIL = IFAIL + 1
    else:
        if KPRINT >= 3:
            _io.write(LUN, "/9X,'I',7X,'X',9X,'D',13X,'ERR'", [])
        NBAD = 0
        for I in range(1, 10):
            RESULT = _pad('  OK', 6)
            ERR = abs(D[I-1] - DC[I-1])
            if ERR > TOL:
                NBAD = NBAD + 1
                RESULT = _pad('**BAD', 6)
            if KPRINT >= 3:
                _io.write(LUN, '5X,I5,F10.2,1P,2E15.5,2X,A', [I, X[I-1], DC[I-1], ERR, RESULT])
        if NBAD != 0:
            IFAIL = IFAIL + 1
            if KPRINT >= 2:
                _io.write(LUN, "/'    **',I5,'  PCH',A2,' RESULTS FAILED TOLERANCE TEST.',                     '  TOL =',1P,E10.3", [NBAD, 'IC', TOL])
        else:
            if KPRINT >= 2:
                _io.write(LUN, "/5X,'  ALL  PCH',A2,' RESULTS OK.'", ['IC'])
    if KPRINT >= 3:
        _io.write(LUN, "/5X,'PCH',A2,' TEST:'", ['IC'])
    pchic((IC, 0), (VC, 0), ([-1.0], 0), ([9], 0), (X, 0), (F, 0), (D, 0), ([1], 0), (WK, 0), ([18], 0), (IERR_, 0))
    if KPRINT >= 3:
        _io.write(LUN, "15X,'EXPECT  IERR =',I5", [0])
    if not comp((IERR_, 0), ([0], 0), _LUN, _KPRINT):
        IFAIL = IFAIL + 1
    else:
        if KPRINT >= 3:
            _io.write(LUN, "/9X,'I',7X,'X',9X,'D',13X,'ERR'", [])
        NBAD = 0
        NBADZ = 0
        for I in range(1, 10):
            RESULT = _pad('  OK', 6)
            if I < 5 or I > 6:
                ERR = abs(D[I-1] - DC[I-1])
                if ERR > TOLZ:
                    NBADZ = NBADZ + 1
                    RESULT = _pad('**BADA', 6)
            else:
                if I == 5:
                    ERR = abs((D[I-1] - DC5)/DC5)
                else:
                    ERR = abs((D[I-1] - DC6)/DC6)
                if ERR > TOLD:
                    NBAD = NBAD + 1
                    RESULT = _pad('**BAD', 6)
            if KPRINT >= 3:
                _io.write(LUN, '5X,I5,F10.2,1P,2E15.5,2X,A', [I, X[I-1], D[I-1], ERR, RESULT])
        if NBADZ != 0 or NBAD != 0:
            IFAIL = IFAIL + 1
            if NBADZ != 0 and KPRINT >= 2:
                _io.write(LUN, "/'    **',I5,'  PCHIC RESULTS FAILED TO AGREE WITH',                            ' PREVIOUS CALL.'", [NBAD])
            if NBAD != 0 and KPRINT >= 2:
                _io.write(LUN, "/'    **',I5,'  PCH',A2,' RESULTS FAILED TOLERANCE TEST.',                     '  TOL =',1P,E10.3", [NBAD, 'IC', TOLD])
        else:
            if KPRINT >= 2:
                _io.write(LUN, "/5X,'  ALL  PCH',A2,' RESULTS OK.'", ['IC'])
    if KPRINT >= 3:
        _io.write(LUN, "/5X,'PCH',A2,' TEST:'", ['SP'])
    pchsp((IC, 0), (VC, 0), ([9], 0), (X, 0), (F, 0), (D, 0), ([1], 0), (WK, 0), ([18], 0), (IERR_, 0))
    if KPRINT >= 3:
        _io.write(LUN, "15X,'EXPECT  IERR =',I5", [0])
    if not comp((IERR_, 0), ([0], 0), _LUN, _KPRINT):
        IFAIL = IFAIL + 1
    else:
        if KPRINT >= 3:
            _io.write(LUN, "/9X,'I',7X,'X',9X,'D',13X,'ERR'", [])
        NBAD = 0
        for I in range(1, 10):
            RESULT = _pad('  OK', 6)
            ERR = abs((D[I-1] - DS[I-1])/DS[I-1])
            if ERR > TOLD:
                NBAD = NBAD + 1
                RESULT = _pad('**BAD', 6)
            if KPRINT >= 3:
                _io.write(LUN, '5X,I5,F10.2,1P,2E15.5,2X,A', [I, X[I-1], D[I-1], ERR, RESULT])
        if NBAD != 0:
            IFAIL = IFAIL + 1
            if KPRINT >= 2:
                _io.write(LUN, "/'    **',I5,'  PCH',A2,' RESULTS FAILED TOLERANCE TEST.',                     '  TOL =',1P,E10.3", [NBAD, 'SP', TOLD])
        else:
            if KPRINT >= 2:
                _io.write(LUN, "/5X,'  ALL  PCH',A2,' RESULTS OK.'", ['SP'])
    if KPRINT >= 2 and IFAIL != 0:
        _io.write(LUN, "/' *** TROUBLE ***',I5,' INTERPOLATION TESTS FAILED.'", [IFAIL])
    if IFAIL == 0:
        IPASS_[oIPASS] = 1
        if KPRINT >= 2:
            _io.write(LUN, "/' ------------  PCHIP PASSED  ALL INTERPOLATION TESTS',          ' ------------'", [])
    else:
        IPASS_[oIPASS] = 0
        if KPRINT >= 1:
            _io.write(LUN, "/' ************  PCHIP FAILED SOME INTERPOLATION TESTS',          ' ************'", [])
    return
