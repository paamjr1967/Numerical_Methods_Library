from .._rt import _io, atan
from ..routines.besj import besj
from ..routines.besy import besy
from ..routines.numxer import numxer
from ..routines.r1mach import r1mach
from ..routines.xerclr import xerclr
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

def bjyck(_LUN, _KPRINT, _IPASS):
    """Quick check for BESJ and BESY."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    KONTRL_ = [0]
    NERR_ = [0]
    NY_ = [0]
    I = IX = K = M = N = NU = 0
    ALP = DEL = ER = FNU = FNUP = RHPI = RX = TOL = X = 0.0
    FATAL = False
    FN = [0.0]*303
    W = [0.0]*305
    XX = [0.0]*305
    Y = [0.0]*305
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if KPRINT >= 2:
                _io.write(LUN, "/ ' QUICK CHECKS FOR BESJ AND BESY' //", [])
            IPASS_[oIPASS] = 1
            RHPI = 0.5/atan(1.0)
            XX[0] = 0.49
            XX[1] = 1.3
            XX[2] = 5.3
            XX[3] = 13.3
            XX[4] = 21.3
            FN[0] = 0.095
            FN[1] = 0.7
            FN[2] = 0.0
            TOL = 500.0*max(r1mach(([4], 0)), 7.1e-15)
            for M in range(1, 4):
                _r2 = range(1, 5)
                for N in _r2:
                    for NU in range(1, 5):
                        FNU = FN[M-1] + 12*(NU - 1)
                        for IX in range(1, 6):
                            if not (IX < 2 and NU > 3):
                                X = XX[IX-1]
                                RX = RHPI/X
                                besj(([X], 0), ([FNU], 0), ([N], 0), (Y, 0), (NY_, 0))
                                if NY_[0] != 0:
                                    continue
                                besy(([X], 0), ([FNU], 0), ([N], 0), (W, 0))
                                FNUP = FNU + N
                                besj(([X], 0), ([FNUP], 0), ([1], 0), (Y, N), (NY_, 0))
                                if NY_[0] != 0:
                                    continue
                                besy(([X], 0), ([FNUP], 0), ([1], 0), (W, N))
                                for I in range(1, N + 1):
                                    ER = Y[I]*W[I-1] - W[I]*Y[I-1] - RX
                                    ER = abs(ER)/RX
                                    if ER > TOL:
                                        IPASS_[oIPASS] = 0
                                        if KPRINT >= 2:
                                            _io.write(LUN, "/ ' ERROR IN QUICK CHECK OF WRONSKIAN', 1P /                      ' M = ', I1,', N = ', I1, ', NU = ', I1, ', IX = ', I1,           ', I = ', I1, /                                                   ' X = ', E14.7, ', ER   = ', E14.7, ', TOL = ', E14.7 /           ' Y(I) = ', E14.7, ', Y(I+1) = ', E14.7 /                         ' W(I) = ', E14.7, ', W(I+1) = ', E14.7", [M, N, NU, IX, I, X, ER, TOL, Y[I-1], Y[I], W[I-1], W[I]])
                else: N = _r2.start + len(_r2)*_r2.step
            N = 2
            FNU = 1.0
            X = r1mach(([4], 0))/100.0
            RX = RHPI/X
            for I in range(1, 4):
                besj(([X], 0), ([FNU], 0), ([N], 0), (Y, 0), (NY_, 0))
                besy(([X], 0), ([FNU], 0), ([N], 0), (W, 0))
                ER = Y[1]*W[0] - W[1]*Y[0] - RX
                ER = abs(ER)/RX
                if ER > TOL:
                    IPASS_[oIPASS] = 0
                    if KPRINT >= 2:
                        _io.write(LUN, "/ ' ERROR IN QUICK CHECK OF SMALL X AND ORDER', 1P /              ' I = ', I1,',  FNU = ', E14.7 /                                  ' X = ', E14.7, ', ER = ', E14.7, ', TOL = ', E14.7 /             ' Y(1) = ', E14.7, ', Y(2) = ', E14.7 /                           ' W(1) = ', E14.7, ', W(2) = ', E14.7", [I, FNU, X, ER, TOL, Y[I-1], Y[I], W[I-1], W[I]])
                    _p1 = 600
                    _j = 600
                    break
                FNU = r1mach(([4], 0))/100.0
                X = XX[2*I-2]
                RX = RHPI/X
            if _j:
                _j = 0; continue
            _p1 = 600
        if _p1 == 600:
            for K in range(1, 3):
                DEL = float(30*(K - 1))
                FNU = 70.0 + DEL
                _r3 = range(1, 3)
                for N in _r3:
                    X = 50.0 + DEL
                    for I in range(1, 6):
                        RX = RHPI/X
                        besj(([X], 0), ([FNU], 0), ([N], 0), (Y, 0), (NY_, 0))
                        if NY_[0] == 0:
                            besy(([X], 0), ([FNU], 0), ([N], 0), (W, 0))
                            if N == 1:
                                FNUP = FNU + 1.0
                                besj(([X], 0), ([FNUP], 0), ([1], 0), (Y, 1), (NY_, 0))
                                if NY_[0] != 0:
                                    continue
                                besy(([X], 0), ([FNUP], 0), ([1], 0), (W, 1))
                            ER = Y[1]*W[0] - Y[0]*W[1] - RX
                            ER = abs(ER)/RX
                            if ER > TOL:
                                IPASS_[oIPASS] = 0
                                if KPRINT >= 2:
                                    _io.write(LUN, "/ ' ERROR IN QUICK CHECK OF LARGE X AND ORDER', 1P /              ' K = ', I1,', N = ', I1, ', I = ', I1 /                          ' X = ', E14.7, ', ER = ', E14.7, ', TOL = ', E14.7 /             ' Y(1) = ', E14.7, ', Y(2) = ', E14.7 /                           ' W(1) = ', E14.7, ', W(2) = ', E14.7", [K, N, I, X, ER, TOL, Y[0], Y[1], W[0], W[1]])
                                _p1 = 800
                                _j = 800
                                break
                            X = X + 10.0
                    if _j: break
                else: N = _r3.start + len(_r3)*_r3.step
                if _j: break
            if _j:
                _j = 0; continue
            _p1 = 800
        if _p1 == 800:
            X = r1mach(([1], 0))*10.0
            ALP = 12.3
            N = 3
            besj(([X], 0), ([ALP], 0), ([N], 0), (Y, 0), (NY_, 0))
            if NY_[0] != 3:
                IPASS_[oIPASS] = 0
                if KPRINT >= 2:
                    _io.write(LUN, "/ ' ERROR IN BESJ UNDERFLOW TEST' /", [])
            xgetf((KONTRL_, 0))
            if KPRINT <= 2:
                xsetf(([0], 0))
            else:
                xsetf(([1], 0))
            FATAL = False
            xerclr()
            if KPRINT >= 3:
                _io.write(LUN, "// ' TRIGGER 7 ERROR CONDITIONS' //", [])
            XX[0] = 1.0
            XX[1] = 1.0
            XX[2] = 1.0
            for I in range(1, 4):
                XX[I-1] = -XX[I-1]
                N = int(XX[2])
                besj((XX, 0), (XX, 1), ([N], 0), (Y, 0), (NY_, 0))
                if numxer((NERR_, 0)) != 2:
                    IPASS_[oIPASS] = 0
                    FATAL = True
                xerclr()
                besy((XX, 0), (XX, 1), ([N], 0), (W, 0))
                if numxer((NERR_, 0)) != 2:
                    IPASS_[oIPASS] = 0
                    FATAL = True
                xerclr()
                XX[I-1] = -XX[I-1]
            X = r1mach(([1], 0))*10.0
            N = 3
            ALP = 2.3
            besy(([X], 0), ([ALP], 0), ([N], 0), (W, 0))
            if numxer((NERR_, 0)) != 6:
                IPASS_[oIPASS] = 0
                FATAL = True
            xerclr()
            xsetf((KONTRL_, 0))
            if FATAL:
                if KPRINT >= 2:
                    _io.write(LUN, "/ ' AT LEAST ONE INCORRECT ARGUMENT TEST FAILED'", [])
            else:
                if KPRINT >= 3:
                    _io.write(LUN, "/ ' ALL INCORRECT ARGUMENT TESTS PASSED'", [])
            if IPASS_[oIPASS] == 1 and KPRINT >= 2:
                _io.write(LUN, "/' **********BESJ AND BESY PASSED ALL TESTS**********'", [])
            if IPASS_[oIPASS] == 0 and KPRINT >= 1:
                _io.write(LUN, "/' **********BESJ OR BESY FAILED SOME TESTS**********'", [])
            return
        break
