from .._rt import _io, _pow, log
from ..routines.d1mach import d1mach
from ..routines.dpsifn import dpsifn

EULER = 0.5772156649015329

def dqcpsi(_LUN, _KPRINT, _IPASS):
    """Quick check for DPSIFN."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IERR_ = [0]
    NZ_ = [0]
    I = IFLG = KODE = M = N = NM = NN = 0
    ER = R1M4 = S = TOL = X = 0.0
    PSI1 = [0.0]*303
    PSI2 = [0.0]*320
    R1M4 = d1mach(([4], 0))
    TOL = 1000.0*max(R1M4, 1e-18)
    if KPRINT >= 3:
        _io.write(LUN, '1H1//35H QUICK CHECK DIAGNOSTICS FOR DPSIFN//', [])
    IFLG = 0
    N = 0
    _r1 = range(1, 3)
    for KODE in _r1:
        for M in range(1, 3):
            S = -EULER + (M - 1)*(-(2.0*log(2.0)))
            X = 1.0 - (M - 1)*0.5
            for I in range(1, 21):
                dpsifn(([X], 0), ([N], 0), ([KODE], 0), ([1], 0), (PSI2, 0), (NZ_, 0), (IERR_, 0))
                PSI1[0] = -S + (KODE - 1)*log(X)
                ER = abs((PSI1[0] - PSI2[0])/PSI1[0])
                if not ER <= TOL:
                    if IFLG == 0:
                        if KPRINT >= 2:
                            _io.write(LUN, '8X, 1HX, 13X, 4HPSI1, 11X, 4HPSI2, 9X, 7HREL ERR,          5X, 4HKODE, 3X, 1HN', [])
                    IFLG = IFLG + 1
                    if KPRINT >= 2:
                        _io.write(LUN, '4E15.6, 2I5', [X, PSI1[0], PSI2[I-1], ER, KODE, N])
                    if IFLG > 200:
                        if KPRINT >= 2:
                            _io.write(LUN, '//52H PROCESSING OF MAIN LOOPS TERMINATED BECAUSE THE NUM, 36HBER OF DIAGNOSTIC PRINTS EXCEEDS 200//', [])
                        IPASS_[oIPASS] = 0
                        if IFLG == 0:
                            IPASS_[oIPASS] = 1
                        return
                S = S + 1.0/X
                X = X + 1.0
    else: KODE = _r1.start + len(_r1)*_r1.step
    KODE = 1
    X = TOL/10000.0
    N = 1
    dpsifn(([X], 0), ([N], 0), ([KODE], 0), ([1], 0), (PSI2, 0), (NZ_, 0), (IERR_, 0))
    PSI1[0] = _pow(X, -N - 1)
    ER = abs((PSI1[0] - PSI2[0])/PSI1[0])
    if not ER <= TOL:
        if IFLG == 0:
            if KPRINT >= 2:
                _io.write(LUN, '8X, 1HX, 13X, 4HPSI1, 11X, 4HPSI2, 9X, 7HREL ERR,          5X, 4HKODE, 3X, 1HN', [])
        IFLG = IFLG + 1
        if KPRINT >= 2:
            _io.write(LUN, '4E15.6, 2I5', [X, PSI1[0], PSI2[0], ER, KODE, N])
    _r2 = range(1, 3)
    for KODE in _r2:
        for M in range(1, 6):
            _r3 = range(1, 17, 5)
            for N in _r3:
                NN = N - 1
                X = 0.1
                for IX in range(1, 26, 2):
                    X = X + 1.0
                    dpsifn(([X], 0), ([NN], 0), ([KODE], 0), ([M], 0), (PSI2, 0), (NZ_, 0), (IERR_, 0))
                    for I in range(1, M + 1):
                        NM = NN + I - 1
                        dpsifn(([X], 0), ([NM], 0), ([KODE], 0), ([1], 0), (PSI1, 0), (NZ_, 0), (IERR_, 0))
                        ER = abs((PSI2[I-1] - PSI1[0])/PSI1[0])
                        if not ER < TOL:
                            if IFLG == 0:
                                if KPRINT >= 2:
                                    _io.write(LUN, '8X, 1HX, 13X, 4HPSI1, 11X, 4HPSI2, 9X, 7HREL ERR,          5X, 4HKODE, 3X, 1HN', [])
                            IFLG = IFLG + 1
                            if KPRINT >= 2:
                                _io.write(LUN, '4E15.6, 2I5', [X, PSI1[0], PSI2[I-1], ER, KODE, NM])
            else: N = _r3.start + len(_r3)*_r3.step
    else: KODE = _r2.start + len(_r2)*_r2.step
    if not (IFLG != 0 or KPRINT < 3):
        _io.write(LUN, '//16H QUICK CHECKS OK//', [])
    IPASS_[oIPASS] = 0
    if IFLG == 0:
        IPASS_[oIPASS] = 1
    return
