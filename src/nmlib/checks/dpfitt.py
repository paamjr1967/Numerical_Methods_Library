from .._rt import _common, _io, sqrt
from ..routines.d1mach import d1mach
from .dcmpar import dcmpar
from ..routines.dp1vlu import dp1vlu
from ..routines.dpcoef import dpcoef
from ..routines.dpolft import dpolft
from .pass_ import pass_
from ..routines.xerclr import xerclr
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

C_DCHECK = _common('DCHECK', 19)

def dpfitt(_LUN, _KPRINT, _IPASS):
    """Quick check for DPOLFT, DPCOEF and DP1VLU."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    YFIT_ = [0.0]
    ICNT_ = [0]
    KONTRL_ = [0]
    I = M = MAXORD = 0
    A = [0.0]*397
    TC = [0.0]*305
    W = [0.0]*311
    X = [0.0]*311
    Y = [0.0]*311
    YP = [0.0]*305
    ITEST = [0]*309
    _p1 = 0
    while True:
        if _p1 == 0:
            if KPRINT >= 2:
                _io.write(LUN, "'1' / ' Test DPOLFT, DPCOEF and DP1VLU'", [])
            for I in range(1, 10):
                ITEST[I-1] = 0
            ICNT_[0] = 0
            C_DCHECK[14] = sqrt(d1mach(([4], 0)))
            M = 11
            for I in range(1, M + 1):
                X[I-1] = float(I - 6)
                Y[I-1] = X[I-1]**4
            W[0] = -1.0
            C_DCHECK[0] = -0.01
            C_DCHECK[13] = C_DCHECK[0]
            MAXORD = 8
            C_DCHECK[15] = 4
            C_DCHECK[12] = 625.0
            C_DCHECK[17] = 1
            dpolft(([M], 0), (X, 0), (Y, 0), (W, 0), ([MAXORD], 0), (C_DCHECK, 16), (C_DCHECK, 0), (C_DCHECK, 1), (C_DCHECK, 18), (A, 0))
            dcmpar((ICNT_, 0), (ITEST, 0))
            if KPRINT != 0:
                if KPRINT == 1 and ITEST[ICNT_[0]-1] == 1:
                    _p1 = 130
                    continue
                _io.write(LUN, "' Exercise DPOLFT'", [])
                _io.write(LUN, "' Input EPS is negative - specified significance level'", [])
                if not (KPRINT <= 2 and ITEST[ICNT_[0]-1] == 1):
                    _io.write(LUN, "' Input EPS =  ', E15.8, '   correct order =  ', I3,              '   R(1) = ', E15.8, '   IERR = ', I1", [C_DCHECK[13], C_DCHECK[15], C_DCHECK[12], C_DCHECK[17]])
                    _io.write(LUN, "' Output EPS = ', E15.8, '   computed order = ', I3,              '   R(1) = ', E15.8, '   IERR = ', I1", [C_DCHECK[0], C_DCHECK[16], C_DCHECK[11], C_DCHECK[18]])
                pass_(_LUN, (ICNT_, 0), (ITEST, ICNT_[0]-1))
            _p1 = 130
        if _p1 == 130:
            C_DCHECK[0] = -1.0
            C_DCHECK[13] = C_DCHECK[0]
            dpolft(([M], 0), (X, 0), (Y, 0), (W, 0), ([MAXORD], 0), (C_DCHECK, 16), (C_DCHECK, 0), (C_DCHECK, 1), (C_DCHECK, 18), (A, 0))
            dcmpar((ICNT_, 0), (ITEST, 0))
            if KPRINT != 0:
                if KPRINT == 1 and ITEST[ICNT_[0]-1] == 1:
                    _p1 = 150
                    continue
                _io.write(LUN, "/ ' Input EPS is negative - computed significance level'", [])
                if not (KPRINT <= 2 and ITEST[ICNT_[0]-1] == 1):
                    _io.write(LUN, "' Maximum order = ', I2", [MAXORD])
                    _io.write(LUN, "' Input EPS =  ', E15.8, '   correct order =  ', I3,              '   R(1) = ', E15.8, '   IERR = ', I1", [C_DCHECK[13], C_DCHECK[15], C_DCHECK[12], C_DCHECK[17]])
                    _io.write(LUN, "' Output EPS = ', E15.8, '   computed order = ', I3,              '   R(1) = ', E15.8, '   IERR = ', I1", [C_DCHECK[0], C_DCHECK[16], C_DCHECK[11], C_DCHECK[18]])
                pass_(_LUN, (ICNT_, 0), (ITEST, ICNT_[0]-1))
            _p1 = 150
        if _p1 == 150:
            W[0] = -1.0
            C_DCHECK[0] = 0.0
            C_DCHECK[13] = C_DCHECK[0]
            C_DCHECK[15] = 5
            MAXORD = 5
            dpolft(([M], 0), (X, 0), (Y, 0), (W, 0), ([MAXORD], 0), (C_DCHECK, 16), (C_DCHECK, 0), (C_DCHECK, 1), (C_DCHECK, 18), (A, 0))
            dcmpar((ICNT_, 0), (ITEST, 0))
            if KPRINT != 0:
                if KPRINT == 1 and ITEST[ICNT_[0]-1] == 1:
                    _p1 = 170
                    continue
                _io.write(LUN, "/ ' Input EPS is zero'", [])
                if not (KPRINT <= 2 and ITEST[ICNT_[0]-1] == 1):
                    _io.write(LUN, "' Maximum order = ', I2", [MAXORD])
                    _io.write(LUN, "' Input EPS =  ', E15.8, '   correct order =  ', I3,              '   R(1) = ', E15.8, '   IERR = ', I1", [C_DCHECK[13], C_DCHECK[15], C_DCHECK[12], C_DCHECK[17]])
                    _io.write(LUN, "' Output EPS = ', E15.8, '   computed order = ', I3,              '   R(1) = ', E15.8, '   IERR = ', I1", [C_DCHECK[0], C_DCHECK[16], C_DCHECK[11], C_DCHECK[18]])
                pass_(_LUN, (ICNT_, 0), (ITEST, ICNT_[0]-1))
            _p1 = 170
        if _p1 == 170:
            C_DCHECK[17] = 1
            C_DCHECK[15] = 4
            C_DCHECK[0] = 75.0*d1mach(([4], 0))
            C_DCHECK[13] = C_DCHECK[0]
            dpolft(([M], 0), (X, 0), (Y, 0), (W, 0), ([MAXORD], 0), (C_DCHECK, 16), (C_DCHECK, 0), (C_DCHECK, 1), (C_DCHECK, 18), (A, 0))
            dcmpar((ICNT_, 0), (ITEST, 0))
            if KPRINT != 0:
                if KPRINT == 1 and ITEST[ICNT_[0]-1] == 1:
                    _p1 = 190
                    continue
                _io.write(LUN, "/ ' Input EPS is positive'", [])
                if not (KPRINT <= 2 and ITEST[ICNT_[0]-1] == 1):
                    _io.write(LUN, "' Maximum order = ', I2", [MAXORD])
                    _io.write(LUN, "' Input EPS =  ', E15.8, '   correct order =  ', I3,              '   R(1) = ', E15.8, '   IERR = ', I1", [C_DCHECK[13], C_DCHECK[15], C_DCHECK[12], C_DCHECK[17]])
                    _io.write(LUN, "' Output EPS = ', E15.8, '   computed order = ', I3,              '   R(1) = ', E15.8, '   IERR = ', I1", [C_DCHECK[0], C_DCHECK[16], C_DCHECK[11], C_DCHECK[18]])
                pass_(_LUN, (ICNT_, 0), (ITEST, ICNT_[0]-1))
            _p1 = 190
        if _p1 == 190:
            C_DCHECK[17] = 2
            M = -2
            xgetf((KONTRL_, 0))
            if KPRINT <= 2:
                xsetf(([0], 0))
            else:
                xsetf(([1], 0))
            xerclr()
            if KPRINT >= 3:
                _io.write(LUN, "/ ' Invalid input'", [])
            dpolft(([M], 0), (X, 0), (Y, 0), (W, 0), ([MAXORD], 0), (C_DCHECK, 16), (C_DCHECK, 0), (C_DCHECK, 1), (C_DCHECK, 18), (A, 0))
            ICNT_[0] = ICNT_[0] + 1
            if C_DCHECK[18] == 2:
                ITEST[ICNT_[0]-1] = 1
                if KPRINT >= 3:
                    _io.write(LUN, "' DPOLFT incorrect argument test ', A /                           ' IERR should be 2.  It is ', I4", ['PASSED', C_DCHECK[18]])
            else:
                if KPRINT >= 2:
                    _io.write(LUN, "' DPOLFT incorrect argument test ', A /                           ' IERR should be 2.  It is ', I4", ['FAILED', C_DCHECK[18]])
            if KPRINT != 0:
                if KPRINT == 1 and ITEST[ICNT_[0]-1] == 1:
                    _p1 = 210
                    continue
                if KPRINT <= 2 and ITEST[ICNT_[0]-1] == 1:
                    pass
                pass_(_LUN, (ICNT_, 0), (ITEST, ICNT_[0]-1))
                xerclr()
                xsetf((KONTRL_, 0))
            _p1 = 210
        if _p1 == 210:
            M = 11
            W[0] = -1.0
            C_DCHECK[0] = 5.0*d1mach(([4], 0))
            C_DCHECK[13] = C_DCHECK[0]
            C_DCHECK[12] = 553.0
            MAXORD = 2
            C_DCHECK[17] = 3
            C_DCHECK[15] = 2
            dpolft(([M], 0), (X, 0), (Y, 0), (W, 0), ([MAXORD], 0), (C_DCHECK, 16), (C_DCHECK, 0), (C_DCHECK, 1), (C_DCHECK, 18), (A, 0))
            dcmpar((ICNT_, 0), (ITEST, 0))
            if KPRINT != 0:
                if KPRINT == 1 and ITEST[ICNT_[0]-1] == 1:
                    _p1 = 230
                    continue
                _io.write(LUN, "/ ' Cannot meet RMS error requirement'", [])
                if not (KPRINT <= 2 and ITEST[ICNT_[0]-1] == 1):
                    _io.write(LUN, "' Maximum order = ', I2", [MAXORD])
                    _io.write(LUN, "' Input EPS =  ', E15.8, '   correct order =  ', I3,              '   R(1) = ', E15.8, '   IERR = ', I1", [C_DCHECK[13], C_DCHECK[15], C_DCHECK[12], C_DCHECK[17]])
                    _io.write(LUN, "' Output EPS = ', E15.8, '   computed order = ', I3,              '   R(1) = ', E15.8, '   IERR = ', I1", [C_DCHECK[0], C_DCHECK[16], C_DCHECK[11], C_DCHECK[18]])
                pass_(_LUN, (ICNT_, 0), (ITEST, ICNT_[0]-1))
            _p1 = 230
        if _p1 == 230:
            C_DCHECK[15] = 4
            C_DCHECK[17] = 4
            C_DCHECK[12] = 625.0
            C_DCHECK[0] = -0.01
            C_DCHECK[13] = C_DCHECK[0]
            MAXORD = 5
            dpolft(([M], 0), (X, 0), (Y, 0), (W, 0), ([MAXORD], 0), (C_DCHECK, 16), (C_DCHECK, 0), (C_DCHECK, 1), (C_DCHECK, 18), (A, 0))
            dcmpar((ICNT_, 0), (ITEST, 0))
            if KPRINT != 0:
                if KPRINT == 1 and ITEST[ICNT_[0]-1] == 1:
                    _p1 = 250
                    continue
                _io.write(LUN, "/ ' Cannot satisfy statistical test'", [])
                if not (KPRINT <= 2 and ITEST[ICNT_[0]-1] == 1):
                    _io.write(LUN, "' Maximum order = ', I2", [MAXORD])
                    _io.write(LUN, "' Input EPS =  ', E15.8, '   correct order =  ', I3,              '   R(1) = ', E15.8, '   IERR = ', I1", [C_DCHECK[13], C_DCHECK[15], C_DCHECK[12], C_DCHECK[17]])
                    _io.write(LUN, "' Output EPS = ', E15.8, '   computed order = ', I3,              '   R(1) = ', E15.8, '   IERR = ', I1", [C_DCHECK[0], C_DCHECK[16], C_DCHECK[11], C_DCHECK[18]])
                pass_(_LUN, (ICNT_, 0), (ITEST, ICNT_[0]-1))
            _p1 = 250
        if _p1 == 250:
            MAXORD = 6
            C_DCHECK[0] = 0.0
            C_DCHECK[13] = C_DCHECK[0]
            Y[5] = 1.0
            for I in range(1, M + 1):
                W[I-1] = 1.0/Y[I-1]**2
            Y[5] = 0.0
            dpolft(([M], 0), (X, 0), (Y, 0), (W, 0), ([MAXORD], 0), (C_DCHECK, 16), (C_DCHECK, 0), (C_DCHECK, 1), (C_DCHECK, 18), (A, 0))
            dpcoef(([4], 0), ([5.0], 0), (TC, 0), (A, 0))
            ICNT_[0] = ICNT_[0] + 1
            if abs(C_DCHECK[11] - TC[0]) <= C_DCHECK[14]:
                ITEST[ICNT_[0]-1] = 1
            if KPRINT != 0:
                if KPRINT == 1 and ITEST[ICNT_[0]-1] == 1:
                    _p1 = 280
                    continue
                _io.write(LUN, "/ ' Exercise DPCOEF'", [])
                if not (KPRINT <= 2 and ITEST[ICNT_[0]-1] == 1):
                    _io.write(LUN, "/ ' For C=1.0, correct coefficient = ', E15.8,                    '   computed = ', E15.8", [C_DCHECK[11], TC[0]])
                pass_(_LUN, (ICNT_, 0), (ITEST, ICNT_[0]-1))
            _p1 = 280
        if _p1 == 280:
            dp1vlu(([6], 0), ([0], 0), (X, 7), (YFIT_, 0), (YP, 0), (A, 0))
            ICNT_[0] = ICNT_[0] + 1
            if abs(C_DCHECK[8] - YFIT_[0]) <= C_DCHECK[14]:
                ITEST[ICNT_[0]-1] = 1
            if KPRINT != 0:
                if KPRINT == 1 and ITEST[ICNT_[0]-1] == 1:
                    _p1 = 300
                    continue
                _io.write(LUN, "/ ' Exercise DP1VLU'", [])
                _io.write(LUN, "' Normal execution'", [])
                if not (KPRINT <= 2 and ITEST[ICNT_[0]-1] == 1):
                    _io.write(LUN, "' For X = ', F5.2, '   correct P(X) = ', E15.8,                   '    P(X) from DP1VLU = ', E15.8", [X[7], C_DCHECK[8], YFIT_[0]])
                pass_(_LUN, (ICNT_, 0), (ITEST, ICNT_[0]-1))
            _p1 = 300
        if _p1 == 300:
            IPASS_[oIPASS] = 1
            for I in range(1, 10):
                IPASS_[oIPASS] = IPASS_[oIPASS]*ITEST[I-1]
            if IPASS_[oIPASS] == 1 and KPRINT >= 3:
                _io.write(LUN, "/' ***************DPOLFT PASSED ALL TESTS***************'", [])
            if IPASS_[oIPASS] == 0 and KPRINT >= 2:
                _io.write(LUN, "/' ***************DPOLFT FAILED SOME TESTS**************'", [])
            return
        break
