from .._rt import _io, log
from ..routines.d1mach import d1mach
from ..routines.dbesi import dbesi
from ..routines.dbesk import dbesk
from ..routines.numxer import numxer
from ..routines.xerclr import xerclr
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

def dbikck(_LUN, _KPRINT, _IPASS):
    """Quick check for DBESI and DBESK."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    KONTRL_ = [0]
    NERR_ = [0]
    NW_ = [0]
    NY_ = [0]
    I = IX = K = KODE = M = N = NU = 0
    ALP = DEL = ER = FNU = FNUP = RX = TOL = X = 0.0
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
                _io.write(LUN, "/ ' QUICK CHECKS FOR DBESI AND DBESK' //", [])
            IPASS_[oIPASS] = 1
            XX[0] = 0.49
            XX[1] = 1.3
            XX[2] = 5.3
            XX[3] = 13.3
            XX[4] = 21.3
            FN[0] = 0.095
            FN[1] = 0.7
            FN[2] = 0.0
            TOL = max(500.0*d1mach(([4], 0)), 7.1e-12)
            _r2 = range(1, 3)
            for KODE in _r2:
                for M in range(1, 4):
                    _r3 = range(1, 5)
                    for N in _r3:
                        for NU in range(1, 5):
                            FNU = FN[M-1] + 12*(NU - 1)
                            for IX in range(1, 6):
                                if not (IX < 2 and NU > 3):
                                    X = XX[IX-1]
                                    RX = 1.0/X
                                    dbesi(([X], 0), ([FNU], 0), ([KODE], 0), ([N], 0), (Y, 0), (NY_, 0))
                                    if NY_[0] != 0:
                                        continue
                                    dbesk(([X], 0), ([FNU], 0), ([KODE], 0), ([N], 0), (W, 0), (NW_, 0))
                                    if NW_[0] != 0:
                                        continue
                                    FNUP = FNU + N
                                    dbesi(([X], 0), ([FNUP], 0), ([KODE], 0), ([1], 0), (Y, N), (NY_, 0))
                                    if NY_[0] != 0:
                                        continue
                                    dbesk(([X], 0), ([FNUP], 0), ([KODE], 0), ([1], 0), (W, N), (NW_, 0))
                                    if NW_[0] != 0:
                                        continue
                                    for I in range(1, N + 1):
                                        ER = Y[I]*W[I-1] + W[I]*Y[I-1] - RX
                                        ER = abs(ER)*X
                                        if ER > TOL:
                                            IPASS_[oIPASS] = 0
                                            if KPRINT >= 2:
                                                _io.write(LUN, "/ ' ERROR IN QUICK CHECK OF WRONSKIAN', 1P /                      ' KODE = ', I1,', M = ', I1, ', N = ', I1, ', NU = ', I1,         ', IX = ', I1, ', I = ', I1 /                                     ' X = ', E14.7, ', ER   = ', E14.7, ', TOL = ', E14.7 /           ' Y(I) = ', E14.7, ', Y(I+1) = ', E14.7 /                         ' W(I) = ', E14.7, ', W(I+1) = ', E14.7", [KODE, M, N, NU, IX, I, X, ER, TOL, Y[I-1], Y[I], W[I-1], W[I]])
                    else: N = _r3.start + len(_r3)*_r3.step
            else: KODE = _r2.start + len(_r2)*_r2.step
            N = 2
            FNU = 1.0
            X = d1mach(([4], 0))
            for I in range(1, 4):
                _p4 = 0
                while True:
                    if _p4 == 0:
                        _r5 = range(1, 3)
                        for KODE in _r5:
                            dbesi(([X], 0), ([FNU], 0), ([KODE], 0), ([N], 0), (Y, 0), (NY_, 0))
                            dbesk(([X], 0), ([FNU], 0), ([KODE], 0), ([N], 0), (W, 0), (NW_, 0))
                            ER = Y[1]*W[0] + W[1]*Y[0] - 1.0/X
                            ER = abs(ER)*X
                            if ER > TOL:
                                IPASS_[oIPASS] = 0
                                if KPRINT >= 2:
                                    _io.write(LUN, "/ ' ERROR IN QUICK CHECK OF SMALL X AND ORDER', 1P /              ' I = ', I1,', KODE = ', I1, ', FNU = ', E14.7 /                  ' X = ', E14.7, ', ER = ', E14.7, ', TOL = ', E14.7 /             ' Y(1) = ', E14.7, ', Y(2) = ', E14.7 /                           ' W(1) = ', E14.7, ', W(2) = ', E14.7", [I, KODE, FNU, X, ER, TOL, Y[0], Y[1], W[0], W[1]])
                                _p4 = 700
                                _j = 700
                                break
                        else: KODE = _r5.start + len(_r5)*_r5.step
                        if _j:
                            _j = 0; continue
                        _p4 = 700
                    if _p4 == 700:
                        FNU = d1mach(([4], 0))/100.0
                        X = XX[2*I-2]
                    break
            KODE = 2
            _r6 = range(1, 3)
            for K in _r6:
                DEL = float(30*(K - 1))
                FNU = 45.0 + DEL
                _r7 = range(1, 3)
                for N in _r7:
                    X = 20.0 + DEL
                    for I in range(1, 6):
                        RX = 1.0/X
                        dbesi(([X], 0), ([FNU], 0), ([KODE], 0), ([N], 0), (Y, 0), (NY_, 0))
                        if NY_[0] == 0:
                            dbesk(([X], 0), ([FNU], 0), ([KODE], 0), ([N], 0), (W, 0), (NW_, 0))
                            if NW_[0] != 0:
                                continue
                            if N == 1:
                                FNUP = FNU + 1.0
                                dbesi(([X], 0), ([FNUP], 0), ([KODE], 0), ([1], 0), (Y, 1), (NY_, 0))
                                if NY_[0] != 0:
                                    continue
                                dbesk(([X], 0), ([FNUP], 0), ([KODE], 0), ([1], 0), (W, 1), (NW_, 0))
                                if NW_[0] != 0:
                                    continue
                            ER = Y[1]*W[0] + Y[0]*W[1] - RX
                            ER = abs(ER)*X
                            if ER > TOL:
                                IPASS_[oIPASS] = 0
                                if KPRINT >= 2:
                                    _io.write(LUN, "/ ' ERROR IN QUICK CHECK OF LARGE X AND ORDER', 1P /              ' K = ', I1,', N = ', I1, ', I = ', I1,                           ', FNUP = ', E14.7 /                                              ' X = ', E14.7, ', ER = ', E14.7, ', TOL = ', E14.7 /             ' Y(1) = ', E14.7, ', Y(2) = ', E14.7 /                           ' W(1) = ', E14.7, ', W(2) = ', E14.7", [K, N, I, FNUP, X, ER, TOL, Y[0], Y[1], W[0], W[1]])
                                _p1 = 760
                                _j = 760
                                break
                            X = X + 10.0
                    if _j: break
                else: N = _r7.start + len(_r7)*_r7.step
                if _j: break
            else: K = _r6.start + len(_r6)*_r6.step
            if _j:
                _j = 0; continue
            _p1 = 760
        if _p1 == 760:
            X = d1mach(([1], 0))*10.0
            ALP = 12.3
            N = 3
            dbesi(([X], 0), ([ALP], 0), ([1], 0), ([N], 0), (Y, 0), (NY_, 0))
            if NY_[0] != 3:
                IPASS_[oIPASS] = 0
                if KPRINT >= 2:
                    _io.write(LUN, "/ ' ERROR IN DBESI UNDERFLOW TEST' /", [])
            X = log(d1mach(([2], 0))/10.0) + 20.0
            ALP = 1.3
            N = 3
            dbesk(([X], 0), ([ALP], 0), ([1], 0), ([N], 0), (W, 0), (NW_, 0))
            if NW_[0] != 3:
                IPASS_[oIPASS] = 0
                if KPRINT >= 2:
                    _io.write(LUN, "/ ' ERROR IN DBESK UNDERFLOW TEST' /", [])
            xgetf((KONTRL_, 0))
            if KPRINT <= 2:
                xsetf(([0], 0))
            else:
                xsetf(([1], 0))
            FATAL = False
            xerclr()
            if KPRINT >= 3:
                _io.write(LUN, "// ' TRIGGER 10 ERROR CONDITIONS' //", [])
            XX[0] = 1.0
            XX[1] = 1.0
            XX[2] = 1.0
            XX[3] = 1.0
            for I in range(1, 5):
                XX[I-1] = -XX[I-1]
                K = int(XX[2])
                N = int(XX[3])
                dbesi((XX, 0), (XX, 1), ([K], 0), ([N], 0), (Y, 0), (NY_, 0))
                if numxer((NERR_, 0)) != 2:
                    IPASS_[oIPASS] = 0
                    FATAL = True
                xerclr()
                dbesk((XX, 0), (XX, 1), ([K], 0), ([N], 0), (W, 0), (NW_, 0))
                if numxer((NERR_, 0)) != 2:
                    IPASS_[oIPASS] = 0
                    FATAL = True
                xerclr()
                XX[I-1] = -XX[I-1]
            X = log(d1mach(([2], 0))/10.0) + 20.0
            N = 3
            ALP = 2.3
            dbesi(([X], 0), ([ALP], 0), ([1], 0), ([N], 0), (Y, 0), (NY_, 0))
            if numxer((NERR_, 0)) != 6:
                IPASS_[oIPASS] = 0
                FATAL = True
            xerclr()
            X = d1mach(([1], 0))*10.0
            dbesk(([X], 0), ([ALP], 0), ([1], 0), ([N], 0), (W, 0), (NW_, 0))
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
                _io.write(LUN, "/' *********DBESI AND DBESK PASSED ALL TESTS***********'", [])
            if IPASS_[oIPASS] == 0 and KPRINT >= 1:
                _io.write(LUN, "/' *********DBESI OR DBESK FAILED SOME TESTS***********'", [])
            return
        break
