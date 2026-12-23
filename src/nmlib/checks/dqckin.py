from .._rt import _io
from ..routines.d1mach import d1mach
from ..routines.dbskin import dbskin
from ..routines.i1mach import i1mach

def dqckin(_LUN, _KPRINT, _IPASS):
    """Quick check for DBSKIN."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IERR_ = [0]
    NZ_ = [0]
    I = IFLG = IX = I1M12 = J = K = KODE = M = MDEL = MM = N = NDEL = 0
    AIX = ER = TOL = X = XINC = 0.0
    V = [0.0]*301
    Y = [0.0]*310
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            TOL = 1000.0*max(d1mach(([4], 0)), 1e-18)
            IFLG = 0
            if KPRINT >= 3:
                _io.write(LUN, '1H1//35H QUICK CHECK DIAGNOSTICS FOR DBSKIN//', [])
            _r2 = range(1, 3)
            for KODE in _r2:
                N = 0
                for NN in range(1, 8):
                    M = 1
                    for MM in range(1, 5):
                        X = 0.0
                        for IX in range(1, 7):
                            if not (N == 0 and IX == 1):
                                dbskin(([X], 0), ([N], 0), ([KODE], 0), ([M], 0), (Y, 0), (NZ_, 0), (IERR_, 0))
                                for K in range(1, M + 1, 2):
                                    J = N + K - 1
                                    dbskin(([X], 0), ([J], 0), ([KODE], 0), ([1], 0), (V, 0), (NZ_, 0), (IERR_, 0))
                                    ER = abs((V[0] - Y[K-1])/V[0])
                                    if not ER <= TOL:
                                        if IFLG == 0:
                                            if KPRINT >= 2:
                                                _io.write(LUN, '8X, 1HX, 13X, 4HV(1), 11X, 4HY(K), 9X, 6HREL ER,           1HR, 5X, 4HKODE, 3X, 1HN, 4X, 1HM, 4X, 1HK', [])
                                        IFLG = IFLG + 1
                                        if KPRINT >= 2:
                                            _io.write(LUN, '4E15.6, 4I5', [X, V[0], Y[K-1], ER, KODE, N, M, K])
                                        if IFLG > 200:
                                            if KPRINT >= 2:
                                                _io.write(LUN, '//52H PROCESSING OF MAIN LOOPS TERMINATED BECAUSE THE NUM, 36HBER OF DIAGNOSTIC PRINTS EXCEEDS 200//', [])
                                            IPASS_[oIPASS] = 0
                                            if IFLG == 0:
                                                IPASS_[oIPASS] = 1
                                            return
                            AIX = float(2*IX - 3)
                            XINC = max(1.0, AIX)
                            X = X + XINC
                        MDEL = max(1, MM - 1)
                        M = M + MDEL
                    NDEL = max(1, 2*N - 2)
                    N = N + NDEL
            else: KODE = _r2.start + len(_r2)*_r2.step
            KODE = 1
            M = 10
            N = 10
            I1M12 = i1mach(([15], 0))
            X = -(2.302*d1mach(([5], 0))*I1M12)
            dbskin(([X], 0), ([N], 0), ([KODE], 0), ([M], 0), (Y, 0), (NZ_, 0), (IERR_, 0))
            if NZ_[0] != M:
                if KPRINT >= 2:
                    _io.write(LUN, '//30H NZ IN UNDERFLOW TEST IS NOT 1//', [])
                IFLG = IFLG + 1
            else:
                _p3 = 0
                while True:
                    if _p3 == 0:
                        for I in range(1, M + 1):
                            if Y[I-1] != 0.0:
                                _p3 = 100
                                _j = 100
                                break
                        if _j:
                            _j = 0; continue
                        _p1 = 110
                        _j = 110
                        break
                    if _p3 == 100:
                        IFLG = IFLG + 1
                        if KPRINT >= 2:
                            _io.write(LUN, '//43H SOME Y VALUE IN UNDERFLOW TEST IS NOT ZERO//', [])
                    break
                if _j:
                    _j = 0; continue
            _p1 = 110
        if _p1 == 110:
            if not (IFLG != 0 or KPRINT < 3):
                _io.write(LUN, '//16H QUICK CHECKS OK//', [])
            IPASS_[oIPASS] = 0
            if IFLG == 0:
                IPASS_[oIPASS] = 1
            return
        break
