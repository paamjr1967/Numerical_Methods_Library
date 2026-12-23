from .._rt import _common, _stop
from ..routines.drotg import drotg
from ..routines.drotmg import drotmg
from .dtest import dtest
from ..routines.srotg import srotg
from ..routines.srotmg import srotmg
from .stest import stest

C_COMBLA = _common('COMBLA', 7)
DZERO = 0.0
D12 = 4096.0
ZERO = 0.0
DA1 = [0.3, 0.4, -0.3, -0.4, -0.3, 0.0, 0.0, 1.0]
DB1 = [0.4, 0.3, 0.4, 0.3, -0.4, 0.0, 1.0, 0.0]
DC1 = [0.6, 0.8, -0.6, 0.8, 0.6, 1.0, 0.0, 1.0]
DS1 = [0.8, 0.6, 0.8, -0.6, 0.8, 0.0, 1.0, 0.0]
DATRUE = [0.5, 0.5, 0.5, -0.5, -0.5, 0.0, 1.0, 1.0]
DBTRUE = [0.0, 0.6, 0.0, -0.6, 0.0, 0.0, 1.0, 0.0]
DAB = [0.1, 0.3, 1.2, 0.2, 0.7, 0.2, 0.6, 4.2, 0.0, 0.0, 0.0, 0.0, 4.0, -1.0, 2.0, 4.0, 6e-10, 0.02, 100000.0, 
    10.0, 40000000000.0, 0.02, 1e-05, 10.0, 2e-10, 0.04, 100000.0, 10.0, 20000000000.0, 0.04, 1e-05, 10.0, 
    4.0, -2.0, 8.0, 4.0]
DTRUE = [0.0, 0.0, 1.3, 0.2, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 4.5, 4.2, 1.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 
    0.0, -2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 4.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.015, 0.0, 10.0, 
    -1.0, 0.0, -0.0001, 0.0, 1.0, 0.0, 0.0, 0.06144, 10.0, -1.0, 4096.0, -1000000.0, 0.0, 1.0, 0.0, 0.0, 
    15.0, 10.0, -1.0, 5e-05, 0.0, 1.0, 0.0, 0.0, 0.0, 15.0, 10.0, -1.0, 500000.0, -4096.0, 1.0, 0.004096, 
    0.0, 0.0, 7.0, 4.0, 0.0, 0.0, -0.5, -0.25, 0.0]

def check0(_SFAC, _DFAC, _KPRINT):
    """(UNKNOWN)"""
    SFAC = _SFAC[0][_SFAC[1]]
    DFAC = _DFAC[0][_DFAC[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    DC_ = [0.0]
    DS_ = [0.0]
    DA_ = [0.0]
    DB_ = [0.0]
    SA_ = [0.0]
    SB_ = [0.0]
    SC_ = [0.0]
    SS_ = [0.0]
    JUMP = K = I = 0
    STRUE = [0.0]*309
    STEMP = [0.0]*309
    DTEMP = [0.0]*309
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            DTRUE[0] = 0.09230769230769231
            DTRUE[1] = 0.27692307692307694
            DTRUE[6] = -0.16666666666666666
            DTRUE[9] = 0.18666666666666668
            DTRUE[10] = 0.6533333333333333
            DTRUE[17] = 0.14285714285714285
            DTRUE[36] = 4.5e-10*(D12*D12)
            DTRUE[38] = 400000.0/(3.0*D12)
            DTRUE[41] = 1.0/D12
            DTRUE[43] = 10000.0/(3.0*D12)
            DTRUE[45] = 40000000000.0/(1.5*D12*D12)
            DTRUE[46] = 0.013333333333333334
            DTRUE[52] = 5e-07*D12
            DTRUE[54] = 0.02666666666666667
            DTRUE[55] = 2e-10/1.5*(D12*D12)
            DTRUE[60] = -DTRUE[41]
            DTRUE[62] = 10000.0/D12
            DTRUE[63] = DTRUE[54]
            DTRUE[64] = 20000000000.0/(1.5*D12*D12)
            DTRUE[72] = 4.571428571428571
            DTRUE[73] = -2.2857142857142856
            DBTRUE[0] = 1.6666666666666667
            DBTRUE[2] = -1.6666666666666667
            DBTRUE[4] = 1.6666666666666667
            JUMP = C_COMBLA[1] - 11
            for K in range(1, 10):
                _p2 = 0
                while True:
                    if _p2 == 0:
                        C_COMBLA[2] = K
                        _t3 = JUMP
                        if _t3 == 1:
                            _p2 = 120
                            continue
                        if _t3 == 2:
                            _p2 = 130
                            continue
                        if _t3 == 3:
                            _p1 = 999
                            _j = 999
                            break
                        if _t3 == 4:
                            _p1 = 999
                            _j = 999
                            break
                        if _t3 == 5:
                            _p2 = 160
                            continue
                        if _t3 == 6:
                            _p2 = 170
                            continue
                        _p2 = 120
                    if _p2 == 120:
                        if K > 8:
                            return
                        SA_[0] = DA1[K-1]
                        SB_[0] = DB1[K-1]
                        srotg((SA_, 0), (SB_, 0), (SC_, 0), (SS_, 0))
                        stest(([1], 0), (SA_, 0), ([DATRUE[K-1]], 0), ([DATRUE[K-1]], 0), _SFAC, _KPRINT)
                        stest(([1], 0), (SB_, 0), ([DBTRUE[K-1]], 0), ([DBTRUE[K-1]], 0), _SFAC, _KPRINT)
                        stest(([1], 0), (SC_, 0), ([DC1[K-1]], 0), ([DC1[K-1]], 0), _SFAC, _KPRINT)
                        stest(([1], 0), (SS_, 0), ([DS1[K-1]], 0), ([DS1[K-1]], 0), _SFAC, _KPRINT)
                        _j = 500
                        break
                    if _p2 == 130:
                        if K > 8:
                            return
                        DA_[0] = DA1[K-1]
                        DB_[0] = DB1[K-1]
                        drotg((DA_, 0), (DB_, 0), (DC_, 0), (DS_, 0))
                        dtest(([1], 0), (DA_, 0), (DATRUE, K-1), (DATRUE, K-1), _DFAC, _KPRINT)
                        dtest(([1], 0), (DB_, 0), (DBTRUE, K-1), (DBTRUE, K-1), _DFAC, _KPRINT)
                        dtest(([1], 0), (DC_, 0), (DC1, K-1), (DC1, K-1), _DFAC, _KPRINT)
                        dtest(([1], 0), (DS_, 0), (DS1, K-1), (DS1, K-1), _DFAC, _KPRINT)
                        _j = 500
                        break
                    if _p2 == 160:
                        for I in range(1, 5):
                            STEMP[I-1] = DAB[I+K*4-5]
                            STEMP[I+3] = ZERO
                        STEMP[8] = ZERO
                        srotmg((STEMP, 0), (STEMP, 1), (STEMP, 2), (STEMP, 3), (STEMP, 4))
                        for I in range(1, 10):
                            STRUE[I-1] = DTRUE[I+K*9-10]
                        stest(([9], 0), (STEMP, 0), (STRUE, 0), (STRUE, 0), _SFAC, _KPRINT)
                        _j = 500
                        break
                    if _p2 == 170:
                        for I in range(1, 5):
                            DTEMP[I-1] = DAB[I+K*4-5]
                            DTEMP[I+3] = DZERO
                        DTEMP[8] = DZERO
                        drotmg((DTEMP, 0), (DTEMP, 1), (DTEMP, 2), (DTEMP, 3), (DTEMP, 4))
                        dtest(([9], 0), (DTEMP, 0), (DTRUE, K*9-9), (DTRUE, K*9-9), _DFAC, _KPRINT)
                    break
                if _j in (500,):
                    _j = 0; continue
                if _j: break
            if _j:
                _j = 0; continue
            return
        if _p1 == 999:
            _stop('CHECK0')
        break
