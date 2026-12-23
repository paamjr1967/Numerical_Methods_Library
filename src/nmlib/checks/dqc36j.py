from .._rt import _frange, _io, _pad, _scmp, _setsub
from ..routines.d1mach import d1mach
from ..routines.drc3jj import drc3jj
from ..routines.drc3jm import drc3jm
from ..routines.drc6j import drc6j
from ..routines.numxer import numxer
from ..routines.xerclr import xerclr
from ..routines.xsetf import xsetf

R3JJ = [0.27888667551135854, -0.09534625892455924, -0.06741998624632421, 0.15331103516796665, 
    -0.15644655469368596, 0.10994504121565506, -0.05536235693131719, 0.017998354511377858]
R3JM = [0.020915897328861524, 0.08537565553215247, 0.09082953708686925, -0.038905437784649936, 
    -0.06637349701656807, 0.06495240405283893, 0.021589431059540375, -0.07789127117852392, 
    0.03597643710595434, 0.05473015000212634, -0.07596786659567616, -0.02192244455398921, 
    0.1011677442807722, 0.07348257262447197]
R6J = [0.034909051383733, -0.03743025039659792, 0.018908663909595603, 0.007342448254928644, 
    -0.023589351850817945, 0.019134769552154367, 0.0012880173977241722, -0.019300183662905264, 
    0.016773059493828887, 0.005501147274850949, -0.02135439790896831, 0.0034603644514353874, 
    0.025209500547955847, 0.014839905612217133, 0.0027085776806331854]

def dqc36j(_LUN, _KPRINT, _IPASS):
    """THIS IS A QUICK CHECK PROGRAM FOR THE SUBROUTINES DRC3JJ, DRC3JM, AND DRC6J, WHICH CALCULATE THE WIGNER COEFFICIENTS, 3J AND 6J."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IER_ = [0]
    NERR_ = [0]
    IERJJ_ = [0]
    IERJM_ = [0]
    L1MIN_ = [0.0]
    L1MAX_ = [0.0]
    M2MIN_ = [0.0]
    M2MAX_ = [0.0]
    STRING = '                                    '
    FMT = '                              '
    FMT2 = '             '
    IPASS1 = IPASS2 = IPASS3 = IPASS4 = IPASS5 = INDEX = I = FIRST = LAST = NSIG = 0
    TOL = L1 = L2 = L3 = M1 = M2 = M3 = X = JJVAL = JMVAL = 0.0
    DIFF = [0.0]*315
    THRCOF = [0.0]*315
    SIXCOF = [0.0]*315
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            TOL = 100.0*d1mach(([3], 0))
            if KPRINT >= 2:
                _io.write(LUN, '*', [' THIS IS DQC36J, A TEST PROGRAM FOR THE ' + 'DOUBLE PRECISION 3J6J PACKAGE.'])
                _io.write(LUN, '*', [' AN EXPLANATION OF THE VARIOUS ' + 'TESTS CAN BE FOUND IN THE PROGRAM COMMENTS.'])
                _io.write(LUN, '*', [])
            X = 0.3333333333333333
            STRING = _pad(_io.sformat('F35.25', [X]), 36)
            for I in range(1, 36):
                if _scmp(STRING[I - 1:I], '3') == 0:
                    FIRST = I
                    _p1 = 300
                    _j = 300
                    break
            if _j:
                _j = 0; continue
            _p1 = 300
        if _p1 == 300:
            for I in range(FIRST, 36):
                if _scmp(STRING[I - 1:I], '3') != 0:
                    LAST = I - 1
                    _p1 = 500
                    _j = 500
                    break
            if _j:
                _j = 0; continue
            LAST = 36
            _p1 = 500
        if _p1 == 500:
            NSIG = LAST - FIRST + 1
            FMT = _setsub(FMT, 1, 16, '(1X,F5.1,T8,G35.')
            FMT = _setsub(FMT, 17, 18, _io.sformat('(I2)', [NSIG]))
            FMT = _setsub(FMT, 19, 27, ',T45,G35.')
            FMT = _setsub(FMT, 28, 29, _io.sformat('(I2)', [NSIG]))
            FMT = _setsub(FMT, 30, 30, ')')
            FMT2 = _setsub(FMT2, 1, 10, '(1X,A,G35.')
            FMT2 = _setsub(FMT2, 11, 12, _io.sformat('(I2)', [NSIG]))
            FMT2 = _setsub(FMT2, 13, 13, ')')
            IPASS1 = 1
            L2 = 4.5
            L3 = 3.5
            M2 = -3.5
            M3 = 2.5
            drc3jj(([L2], 0), ([L3], 0), ([M2], 0), ([M3], 0), (L1MIN_, 0), (L1MAX_, 0), (THRCOF, 0), ([15], 0), (IER_, 0))
            if IER_[0] != 0:
                IPASS1 = 0
            else:
                _r2 = _frange(L1MIN_[0], L1MAX_[0], 1.0)
                for L1 in _r2:
                    INDEX = int(L1 - L1MIN_[0]) + 1
                    M1 = 1.0
                    DIFF[INDEX-1] = abs(THRCOF[INDEX-1] - R3JJ[INDEX-1])
                    if DIFF[INDEX-1] > abs(R3JJ[INDEX-1])*TOL:
                        IPASS1 = 0
            if KPRINT >= 3 or KPRINT == 2 and IPASS1 == 0:
                _io.write(LUN, '*', [' TEST 1, RECURRENCE IN L1, COMPARE VALUES OF 3J ', 'CALCULATED BY DRC3JJ TO'])
                _io.write(LUN, '*', [' VALUES CALCULATED BY EXPLICIT FORMULA FROM ', "MESSIAH'S QUANTUM MECHANICS"])
                _io.write(LUN, "'              L2 = ',F5.1,'   L3 = ',F5.1", [L2, L3])
                _io.write(LUN, "' M1 = ',F5.1,'   M2 = ',F5.1,'   M3 = ',F5.1", [M1, M2, M3])
                if IER_[0] != 0:
                    _io.write(LUN, '*', [' ERROR RETURNED FROM SUBROUTINE ', 'DRC3JJ: IER =', IER_[0]])
                else:
                    _io.write(LUN, "'    L1',T31,'DRC3JJ VALUE',T67,'FORMULA VALUE'", [])
                    _r3 = _frange(L1MIN_[0], L1MAX_[0], 1.0)
                    for L1 in _r3:
                        INDEX = int(L1 - L1MIN_[0]) + 1
                        _io.write(LUN, FMT, [L1, THRCOF[INDEX-1], R3JJ[INDEX-1]])
                        if DIFF[INDEX-1] > abs(R3JJ[INDEX-1])*TOL:
                            _io.write(LUN, '(1X,A,F5.1)', ['DIFFERENCE EXCEEDS ERROR ' + 'TOLERANCE FOR L1 =', L1])
            if IPASS1 == 0:
                if KPRINT >= 1:
                    _io.write(LUN, '*', [' ***** ***** TEST 1 FAILED ***** *****'])
                    _io.write(LUN, '*', [])
            else:
                if KPRINT >= 2:
                    _io.write(LUN, '*', [' ***** ***** TEST 1 PASSED ***** *****'])
                    _io.write(LUN, '*', [])
            IPASS2 = 1
            L1 = 8.0
            L2 = 7.5
            L3 = 6.5
            M1 = 1.0
            drc3jm(([L1], 0), ([L2], 0), ([L3], 0), ([M1], 0), (M2MIN_, 0), (M2MAX_, 0), (THRCOF, 0), ([15], 0), (IER_, 0))
            if IER_[0] != 0:
                IPASS2 = 0
            else:
                _r4 = _frange(M2MIN_[0], M2MAX_[0], 1.0)
                for M2 in _r4:
                    INDEX = int(M2 - M2MIN_[0]) + 1
                    M3 = -M1 - M2
                    DIFF[INDEX-1] = abs(THRCOF[INDEX-1] - R3JM[INDEX-1])
                    if DIFF[INDEX-1] > abs(R3JM[INDEX-1])*TOL:
                        IPASS2 = 0
            if KPRINT >= 3 or KPRINT == 2 and IPASS2 == 0:
                _io.write(LUN, '*', [' TEST 2, RECURRENCE IN M2, COMPARE VALUES OF 3J ', 'CALCULATED BY DRC3JM TO'])
                _io.write(LUN, '*', [' VALUES CALCULATED BY EXPLICIT FORMULA FROM ', "MESSIAH'S QUANTUM MECHANICS"])
                _io.write(LUN, "' L1 = ',F5.1,'   L2 = ',F5.1,'   L3 = ',F5.1", [L1, L2, L3])
                _io.write(LUN, "' M1 = ',F5.1,'                M3 = -(M1+M2)'", [M1])
                if IER_[0] != 0:
                    _io.write(LUN, '*', [' ERROR RETURNED FROM SUBROUTINE ', 'DRC3JM: IER =', IER_[0]])
                else:
                    _io.write(LUN, "'    M2',T31,'DRC3JM VALUE',T67,'FORMULA VALUE'", [])
                    _r5 = _frange(M2MIN_[0], M2MAX_[0], 1.0)
                    for M2 in _r5:
                        INDEX = int(M2 - M2MIN_[0]) + 1
                        _io.write(LUN, FMT, [M2, THRCOF[INDEX-1], R3JM[INDEX-1]])
                        if DIFF[INDEX-1] > abs(R3JM[INDEX-1])*TOL:
                            _io.write(LUN, '(1X,A,F5.1)', ['DIFFERENCE EXCEEDS ERROR ' + 'TOLERANCE FOR M2 =', M2])
            if IPASS2 == 0:
                if KPRINT >= 1:
                    _io.write(LUN, '*', [' ***** ***** TEST 2 FAILED ***** *****'])
                    _io.write(LUN, '*', [])
            else:
                if KPRINT >= 2:
                    _io.write(LUN, '*', [' ***** ***** TEST 2 PASSED ***** *****'])
                    _io.write(LUN, '*', [])
            IPASS3 = 1
            L1 = 100.0
            L2 = 2.0
            L3 = 100.0
            M1 = -10.0
            M2 = 0.0
            M3 = 10.0
            drc3jj(([L2], 0), ([L3], 0), ([M2], 0), ([M3], 0), (L1MIN_, 0), (L1MAX_, 0), (THRCOF, 0), ([15], 0), (IERJJ_, 0))
            JJVAL = THRCOF[2]
            drc3jm(([L1], 0), ([L2], 0), ([L3], 0), ([M1], 0), (M2MIN_, 0), (M2MAX_, 0), (THRCOF, 0), ([15], 0), (IERJM_, 0))
            JMVAL = THRCOF[2]
            if IERJJ_[0] != 0 or IERJM_[0] != 0:
                IPASS3 = 0
            else:
                DIFF[0] = abs(JJVAL - JMVAL)
                if DIFF[0] > 0.5*abs(JJVAL + JMVAL)*TOL:
                    IPASS3 = 0
            if KPRINT >= 3 or KPRINT == 2 and IPASS3 == 0:
                _io.write(LUN, '*', [' TEST 3, COMPARE A COMMON VALUE CALCULATED BY ', 'BOTH DRC3JJ AND DRC3JM'])
                _io.write(LUN, '*', [' L1 = 100.0   L2 =   2.0   L3 = 100.0'])
                _io.write(LUN, '*', [' M1 = -10.0   M2 =   0.0   M3 =  10.0'])
                if IERJJ_[0] != 0:
                    _io.write(LUN, '*', [' ERROR RETURNED FROM SUBROUTINE ', 'DRC3JJ: IER =', IERJJ_[0]])
                elif IERJM_[0] != 0:
                    _io.write(LUN, '*', [' ERROR RETURNED FROM SUBROUTINE ', 'DRC3JM: IER =', IERJM_[0]])
                else:
                    _io.write(LUN, FMT2, ['DRC3JJ VALUE =', JJVAL])
                    _io.write(LUN, FMT2, ['DRC3JM VALUE =', JMVAL])
                    if DIFF[0] > 0.5*abs(JJVAL + JMVAL)*TOL:
                        _io.write(LUN, '(1X,A)', ['DIFFERENCE EXCEEDS ERROR TOLERANCE'])
            if IPASS3 == 0:
                if KPRINT >= 1:
                    _io.write(LUN, '*', [' ***** ***** TEST 3 FAILED ***** *****'])
                    _io.write(LUN, '*', [])
            else:
                if KPRINT >= 2:
                    _io.write(LUN, '*', [' ***** ***** TEST 3 PASSED ***** *****'])
                    _io.write(LUN, '*', [])
            IPASS4 = 1
            L2 = 8.0
            L3 = 7.0
            M1 = 6.5
            M2 = 7.5
            M3 = 7.5
            drc6j(([L2], 0), ([L3], 0), ([M1], 0), ([M2], 0), ([M3], 0), (L1MIN_, 0), (L1MAX_, 0), (SIXCOF, 0), ([15], 0), (IER_, 0))
            if IER_[0] != 0:
                IPASS4 = 0
            else:
                _r6 = _frange(L1MIN_[0], L1MAX_[0], 1.0)
                for L1 in _r6:
                    INDEX = int(L1 - L1MIN_[0]) + 1
                    DIFF[INDEX-1] = abs(SIXCOF[INDEX-1] - R6J[INDEX-1])
                    if DIFF[INDEX-1] > abs(R6J[INDEX-1])*TOL:
                        IPASS4 = 0
            if KPRINT >= 3 or KPRINT == 2 and IPASS4 == 0:
                _io.write(LUN, '*', [' TEST 4, RECURRENCE IN L1, COMPARE VALUES OF 6J ', 'CALCULATED BY DRC6J TO'])
                _io.write(LUN, '*', [' VALUES CALCULATED BY EXPLICIT FORMULA FROM ', "MESSIAH'S QUANTUM MECHANICS"])
                _io.write(LUN, "'              L2 = ',F5.1,'   L3 = ',F5.1", [L2, L3])
                _io.write(LUN, "' M1 = ',F5.1,'   M2 = ',F5.1,'   M3 = ',F5.1", [M1, M2, M3])
                if IER_[0] != 0:
                    _io.write(LUN, '*', [' ERROR RETURNED FROM SUBROUTINE ', 'DRC6J: IER =', IER_[0]])
                else:
                    _io.write(LUN, "'    L1',T32,'DRC6J VALUE',T67,'FORMULA VALUE'", [])
                    _r7 = _frange(L1MIN_[0], L1MAX_[0], 1.0)
                    for L1 in _r7:
                        INDEX = int(L1 - L1MIN_[0]) + 1
                        _io.write(LUN, FMT, [L1, SIXCOF[INDEX-1], R6J[INDEX-1]])
                        if DIFF[INDEX-1] > abs(R6J[INDEX-1])*TOL:
                            _io.write(LUN, '(1X,A,F5.1)', ['DIFFERENCE EXCEEDS ERROR ' + 'TOLERANCE FOR L1 =', L1])
            if IPASS4 == 0:
                if KPRINT >= 1:
                    _io.write(LUN, '*', [' ***** ***** TEST 4 FAILED ***** *****'])
                    _io.write(LUN, '*', [])
            else:
                if KPRINT >= 2:
                    _io.write(LUN, '*', [' ***** ***** TEST 4 PASSED ***** *****'])
                    _io.write(LUN, '*', [])
            IPASS5 = 1
            if KPRINT <= 2:
                xsetf(([0], 0))
            else:
                xsetf(([-1], 0))
            if KPRINT >= 3:
                _io.write(LUN, '*', [' TEST 5, CHECK FOR PROPER HANDLING ', 'OF INVALID INPUT'])
            L2 = 2.0
            L3 = 100.0
            M1 = -6.0
            M2 = -4.0
            M3 = 10.0
            if KPRINT >= 3:
                _io.write(LUN, '*', [])
            xerclr()
            drc3jj(([L2], 0), ([L3], 0), ([M2], 0), ([M3], 0), (L1MIN_, 0), (L1MAX_, 0), (THRCOF, 0), ([15], 0), (IER_, 0))
            if numxer((NERR_, 0)) != IER_[0]:
                IPASS5 = 0
            L2 = 2.0
            L3 = 99.5
            M1 = -10.0
            M2 = 0.0
            M3 = 10.0
            if KPRINT >= 3:
                _io.write(LUN, '*', [])
            xerclr()
            drc3jj(([L2], 0), ([L3], 0), ([M2], 0), ([M3], 0), (L1MIN_, 0), (L1MAX_, 0), (THRCOF, 0), ([15], 0), (IER_, 0))
            if numxer((NERR_, 0)) != IER_[0]:
                IPASS5 = 0
            L2 = 3.2
            L3 = 4.5
            M1 = -1.3
            M2 = 0.8
            M3 = 0.5
            if KPRINT >= 3:
                _io.write(LUN, '*', [])
            xerclr()
            drc3jj(([L2], 0), ([L3], 0), ([M2], 0), ([M3], 0), (L1MIN_, 0), (L1MAX_, 0), (THRCOF, 0), ([15], 0), (IER_, 0))
            if numxer((NERR_, 0)) != IER_[0]:
                IPASS5 = 0
            L2 = 10.0
            L3 = 150.0
            M1 = -10.0
            M2 = 0.0
            M3 = 10.0
            if KPRINT >= 3:
                _io.write(LUN, '*', [])
            xerclr()
            drc3jj(([L2], 0), ([L3], 0), ([M2], 0), ([M3], 0), (L1MIN_, 0), (L1MAX_, 0), (THRCOF, 0), ([15], 0), (IER_, 0))
            if numxer((NERR_, 0)) != IER_[0]:
                IPASS5 = 0
            L1 = 100.0
            L2 = 2.0
            L3 = 100.0
            M1 = 150.0
            if KPRINT >= 3:
                _io.write(LUN, '*', [])
            xerclr()
            drc3jm(([L1], 0), ([L2], 0), ([L3], 0), ([M1], 0), (M2MIN_, 0), (M2MAX_, 0), (THRCOF, 0), ([15], 0), (IER_, 0))
            if numxer((NERR_, 0)) != IER_[0]:
                IPASS5 = 0
            L1 = 20.0
            L2 = 5.0
            L3 = 10.0
            M1 = -10.0
            if KPRINT >= 3:
                _io.write(LUN, '*', [])
            xerclr()
            drc3jm(([L1], 0), ([L2], 0), ([L3], 0), ([M1], 0), (M2MIN_, 0), (M2MAX_, 0), (THRCOF, 0), ([15], 0), (IER_, 0))
            if numxer((NERR_, 0)) != IER_[0]:
                IPASS5 = 0
            L1 = 1.0
            L2 = 1.3
            L3 = 1.5
            M1 = 0.0
            if KPRINT >= 3:
                _io.write(LUN, '*', [])
            xerclr()
            drc3jm(([L1], 0), ([L2], 0), ([L3], 0), ([M1], 0), (M2MIN_, 0), (M2MAX_, 0), (THRCOF, 0), ([15], 0), (IER_, 0))
            if numxer((NERR_, 0)) != IER_[0]:
                IPASS5 = 0
            L1 = 1.0
            L2 = 1.3
            L3 = 1.7
            M1 = 0.0
            if KPRINT >= 3:
                _io.write(LUN, '*', [])
            xerclr()
            drc3jm(([L1], 0), ([L2], 0), ([L3], 0), ([M1], 0), (M2MIN_, 0), (M2MAX_, 0), (THRCOF, 0), ([15], 0), (IER_, 0))
            if numxer((NERR_, 0)) != IER_[0]:
                IPASS5 = 0
            L1 = 100.0
            L2 = 10.0
            L3 = 110.0
            M1 = -10.0
            if KPRINT >= 3:
                _io.write(LUN, '*', [])
            xerclr()
            drc3jm(([L1], 0), ([L2], 0), ([L3], 0), ([M1], 0), (M2MIN_, 0), (M2MAX_, 0), (THRCOF, 0), ([15], 0), (IER_, 0))
            if numxer((NERR_, 0)) != IER_[0]:
                IPASS5 = 0
            L2 = 0.5
            L3 = 1.0
            M1 = 0.5
            M2 = 2.0
            M3 = 3.0
            if KPRINT >= 3:
                _io.write(LUN, '*', [])
            xerclr()
            drc6j(([L2], 0), ([L3], 0), ([M1], 0), ([M2], 0), ([M3], 0), (L1MIN_, 0), (L1MAX_, 0), (SIXCOF, 0), ([15], 0), (IER_, 0))
            if numxer((NERR_, 0)) != IER_[0]:
                IPASS5 = 0
            L2 = 1.0
            L3 = 3.0
            M1 = 5.0
            M2 = 6.0
            M3 = 2.0
            if KPRINT >= 3:
                _io.write(LUN, '*', [])
            xerclr()
            drc6j(([L2], 0), ([L3], 0), ([M1], 0), ([M2], 0), ([M3], 0), (L1MIN_, 0), (L1MAX_, 0), (SIXCOF, 0), ([15], 0), (IER_, 0))
            if numxer((NERR_, 0)) != IER_[0]:
                IPASS5 = 0
            L2 = 4.0
            L3 = 1.0
            M1 = 5.0
            M2 = 3.0
            M3 = 2.0
            if KPRINT >= 3:
                _io.write(LUN, '*', [])
            xerclr()
            drc6j(([L2], 0), ([L3], 0), ([M1], 0), ([M2], 0), ([M3], 0), (L1MIN_, 0), (L1MAX_, 0), (SIXCOF, 0), ([15], 0), (IER_, 0))
            if numxer((NERR_, 0)) != IER_[0]:
                IPASS5 = 0
            L2 = 0.9
            L3 = 0.5
            M1 = 0.9
            M2 = 0.4
            M3 = 0.2
            if KPRINT >= 3:
                _io.write(LUN, '*', [])
            xerclr()
            drc6j(([L2], 0), ([L3], 0), ([M1], 0), ([M2], 0), ([M3], 0), (L1MIN_, 0), (L1MAX_, 0), (SIXCOF, 0), ([15], 0), (IER_, 0))
            if numxer((NERR_, 0)) != IER_[0]:
                IPASS5 = 0
            L2 = 50.0
            L3 = 25.0
            M1 = 15.0
            M2 = 30.0
            M3 = 40.0
            if KPRINT >= 3:
                _io.write(LUN, '*', [])
            xerclr()
            drc6j(([L2], 0), ([L3], 0), ([M1], 0), ([M2], 0), ([M3], 0), (L1MIN_, 0), (L1MAX_, 0), (SIXCOF, 0), ([15], 0), (IER_, 0))
            if numxer((NERR_, 0)) != IER_[0]:
                IPASS5 = 0
            if IPASS5 == 0:
                if KPRINT >= 1:
                    _io.write(LUN, '*', [' ***** ***** TEST 5 FAILED ***** *****'])
                    _io.write(LUN, '*', [])
            else:
                if KPRINT >= 2:
                    _io.write(LUN, '*', [' ***** ***** TEST 5 PASSED ***** *****'])
                    _io.write(LUN, '*', [])
            if IPASS1 == 0 or IPASS2 == 0 or IPASS3 == 0 or IPASS4 == 0 or IPASS5 == 0:
                IPASS_[oIPASS] = 0
                if KPRINT >= 1:
                    _io.write(LUN, "' ***** DQC36J  FAILED SOME TESTS *****'", [])
            else:
                IPASS_[oIPASS] = 1
                if KPRINT >= 2:
                    _io.write(LUN, "' ***** DQC36J  PASSED ALL TESTS  *****'", [])
            return
        break
