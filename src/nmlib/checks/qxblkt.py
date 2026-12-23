from .._rt import _io, _pow
from ..routines.blktri import blktri

def qxblkt(_LUN, _KPRINT, _IPASS):
    """"""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    M_ = [0]
    IERROR_ = [0]
    ERMAX = DELTAS = DELTAT = HDS = TDS = TEMP1 = TEMP2 = TEMP3 = HDT = TDT = ERR = Z = 0.0
    IFLG = NP = N = MP = IDIMY = I = J = 0
    Y = [0.0]*8175
    AM = [0.0]*375
    BM = [0.0]*375
    CM = [0.0]*375
    AN = [0.0]*405
    BN = [0.0]*405
    CN = [0.0]*405
    W = [0.0]*2252
    S = [0.0]*375
    T = [0.0]*405
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            ERMAX = 0.001
            IFLG = 0
            NP = 1
            N = 63
            MP = 1
            M_[0] = 50
            IDIMY = 75
            DELTAS = 1.0/(M_[0] + 1)
            for I in range(1, M_[0] + 1):
                S[I-1] = I*DELTAS
            DELTAT = 1.0/(N + 1)
            for J in range(1, N + 1):
                T[J-1] = J*DELTAT
            HDS = DELTAS/2.0
            TDS = DELTAS + DELTAS
            for I in range(1, M_[0] + 1):
                TEMP1 = 1.0/(S[I-1]*TDS)
                TEMP2 = 1.0/((S[I-1] - HDS)*TDS)
                TEMP3 = 1.0/((S[I-1] + HDS)*TDS)
                AM[I-1] = TEMP1*TEMP2
                CM[I-1] = TEMP1*TEMP3
                BM[I-1] = -(AM[I-1] + CM[I-1])
            HDT = DELTAT/2.0
            TDT = DELTAT + DELTAT
            for J in range(1, N + 1):
                TEMP1 = 1.0/(T[J-1]*TDT)
                TEMP2 = 1.0/((T[J-1] - HDT)*TDT)
                TEMP3 = 1.0/((T[J-1] + HDT)*TDT)
                AN[J-1] = TEMP1*TEMP2
                CN[J-1] = TEMP1*TEMP3
                BN[J-1] = -(AN[J-1] + CN[J-1])
            for J in range(1, N + 1):
                for I in range(1, M_[0] + 1):
                    Y[I+J*75-76] = 3.75*S[I-1]*T[J-1]*(_pow(S[I-1], 4.0) + _pow(T[J-1], 4.0))
            for J in range(1, N + 1):
                Y[M_[0]+J*75-76] = Y[M_[0]+J*75-76] - CM[M_[0]-1]*_pow(T[J-1], 5.0)
            for I in range(1, M_[0] + 1):
                Y[I+N*75-76] = Y[I+N*75-76] - CN[N-1]*_pow(S[I-1], 5.0)
            while True:
                blktri(([IFLG], 0), ([NP], 0), ([N], 0), (AN, 0), (BN, 0), (CN, 0), ([MP], 0), (M_, 0), (AM, 0), (BM, 0), (CM, 0), ([IDIMY], 0), (Y, 0), (IERROR_, 0), (W, 0))
                IFLG = IFLG + 1
                _t2 = IFLG - 1
                if _t2 <= 0:
                    continue
                _p1 = 110
                _j = 110
                break
            if _j:
                _j = 0; continue
            _p1 = 110
        if _p1 == 110:
            ERR = 0.0
            for J in range(1, N + 1):
                for I in range(1, M_[0] + 1):
                    Z = abs(Y[I+J*75-76] - _pow(S[I-1]*T[J-1], 5.0))
                    if Z > ERR:
                        ERR = Z
            IPASS_[oIPASS] = 1
            if ERR > ERMAX:
                IPASS_[oIPASS] = 0
            if KPRINT == 0:
                return
            if KPRINT >= 2 or IPASS_[oIPASS] == 0:
                _io.write(LUN, "'1',20X,'SUBROUTINE BLKTRI EXAMPLE'///                            10X,'THE OUTPUT FROM THE NCAR CONTROL DATA 7600 WAS'//            32X,'IERROR = 0'/                                                 18X,'DISCRETIZATION ERROR = 1.6478E-05'/                          12X,'REQUIRED LENGTH OF W ARRAY = 823'//                          10X,'THE OUTPUT FROM YOUR COMPUTER IS'//                          32X,'IERROR =',I2/                                                18X,'DISCRETIZATION ERROR =',1PE12.5/                             12X,'REQUIRED LENGTH OF W ARRAY =', I4", [IERROR_[0], ERR, int(W[0])])
                if IPASS_[oIPASS] == 1:
                    _io.write(LUN, "60X,'PASS'/", [])
                else:
                    _io.write(LUN, "60X,'FAIL'/", [])
            return
        break
