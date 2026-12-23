from .._rt import _common, _rview
from ..routines.cscal import cscal
from ..routines.csscal import csscal
from ..routines.dasum import dasum
from ..routines.dnrm2 import dnrm2
from ..routines.dscal import dscal
from .dtest import dtest
from ..routines.icamax import icamax
from ..routines.idamax import idamax
from ..routines.isamax import isamax
from .itest import itest
from ..routines.sasum import sasum
from ..routines.scasum import scasum
from ..routines.scnrm2 import scnrm2
from ..routines.snrm2 import snrm2
from ..routines.sscal import sscal
from .stest import stest

C_COMBLA = _common('COMBLA', 7)
DA = 0.3
CA = complex(0.4, -0.7)
SA = 0.3
ITRUE2 = [0, 1, 2, 2, 3]
ITRUE3 = [0, 1, 2, 2, 2]
DV = [0.1, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 0.3, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 0.3, -0.4, 4.0, 4.0, 
    4.0, 4.0, 4.0, 4.0, 0.2, -0.6, 0.3, 5.0, 5.0, 5.0, 5.0, 5.0, 0.1, -0.3, 0.5, -0.1, 6.0, 6.0, 6.0, 6.0, 
    0.1, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 0.3, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 0.3, 2.0, -0.4, 2.0, 
    2.0, 2.0, 2.0, 2.0, 0.2, 3.0, -0.6, 5.0, 0.3, 2.0, 2.0, 2.0, 0.1, 4.0, -0.3, 6.0, -0.5, 7.0, -0.1, 3.0]
DTRUE1 = [0.0, 0.3, 0.5, 0.7, 0.6]
DTRUE3 = [0.0, 0.3, 0.7, 1.1, 1.0]
DTRUE5 = [0.1, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 0.09, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 0.09, -0.12, 4.0, 4.0, 
    4.0, 4.0, 4.0, 4.0, 0.06, -0.18, 0.09, 5.0, 5.0, 5.0, 5.0, 5.0, 0.03, -0.09, 0.15, -0.03, 6.0, 6.0, 6.0, 
    6.0, 0.1, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 0.09, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 0.09, 2.0, -0.12, 
    2.0, 2.0, 2.0, 2.0, 2.0, 0.06, 3.0, -0.18, 5.0, 0.09, 2.0, 2.0, 2.0, 0.03, 4.0, -0.09, 6.0, -0.15, 7.0, 
    -0.03, 3.0]
STRUE2 = [0.0, 0.5, 0.6, 0.7, 0.7]
STRUE4 = [0.0, 0.7, 1.0, 1.3, 1.7]
CV = [complex(0.1, 0.1), complex(1.0, 2.0), complex(1.0, 2.0), complex(1.0, 2.0), complex(1.0, 2.0), 
    complex(1.0, 2.0), complex(1.0, 2.0), complex(1.0, 2.0), complex(0.3, -0.4), complex(3.0, 4.0), 
    complex(3.0, 4.0), complex(3.0, 4.0), complex(3.0, 4.0), complex(3.0, 4.0), complex(3.0, 4.0), 
    complex(3.0, 4.0), complex(0.1, -0.3), complex(0.5, -0.1), complex(5.0, 6.0), complex(5.0, 6.0), 
    complex(5.0, 6.0), complex(5.0, 6.0), complex(5.0, 6.0), complex(5.0, 6.0), complex(0.1, 0.1), 
    complex(-0.6, 0.1), complex(0.1, -0.3), complex(7.0, 8.0), complex(7.0, 8.0), complex(7.0, 8.0), 
    complex(7.0, 8.0), complex(7.0, 8.0), complex(0.3, 0.1), complex(0.1, 0.4), complex(0.4, 0.1), 
    complex(0.1, 0.2), complex(2.0, 3.0), complex(2.0, 3.0), complex(2.0, 3.0), complex(2.0, 3.0), 
    complex(0.1, 0.1), complex(4.0, 5.0), complex(4.0, 5.0), complex(4.0, 5.0), complex(4.0, 5.0), 
    complex(4.0, 5.0), complex(4.0, 5.0), complex(4.0, 5.0), complex(0.3, -0.4), complex(6.0, 7.0), 
    complex(6.0, 7.0), complex(6.0, 7.0), complex(6.0, 7.0), complex(6.0, 7.0), complex(6.0, 7.0), 
    complex(6.0, 7.0), complex(0.1, -0.3), complex(8.0, 9.0), complex(0.5, -0.1), complex(2.0, 5.0), 
    complex(2.0, 5.0), complex(2.0, 5.0), complex(2.0, 5.0), complex(2.0, 5.0), complex(0.1, 0.1), 
    complex(3.0, 6.0), complex(-0.6, 0.1), complex(4.0, 7.0), complex(0.1, -0.3), complex(7.0, 2.0), 
    complex(7.0, 2.0), complex(7.0, 2.0), complex(0.3, 0.1), complex(5.0, 8.0), complex(0.1, 0.4), 
    complex(6.0, 9.0), complex(0.4, 0.1), complex(8.0, 3.0), complex(0.1, 0.2), complex(9.0, 4.0)]
CTRUE5 = [complex(0.1, 0.1), complex(1.0, 2.0), complex(1.0, 2.0), complex(1.0, 2.0), complex(1.0, 2.0), 
    complex(1.0, 2.0), complex(1.0, 2.0), complex(1.0, 2.0), complex(-0.16, -0.37), complex(3.0, 4.0), 
    complex(3.0, 4.0), complex(3.0, 4.0), complex(3.0, 4.0), complex(3.0, 4.0), complex(3.0, 4.0), 
    complex(3.0, 4.0), complex(-0.17, -0.19), complex(0.13, -0.39), complex(5.0, 6.0), complex(5.0, 6.0), 
    complex(5.0, 6.0), complex(5.0, 6.0), complex(5.0, 6.0), complex(5.0, 6.0), complex(0.11, -0.03), 
    complex(-0.17, 0.46), complex(-0.17, -0.19), complex(7.0, 8.0), complex(7.0, 8.0), complex(7.0, 8.0), 
    complex(7.0, 8.0), complex(7.0, 8.0), complex(0.19, -0.17), complex(0.32, 0.09), complex(0.23, -0.24), 
    complex(0.18, 0.01), complex(2.0, 3.0), complex(2.0, 3.0), complex(2.0, 3.0), complex(2.0, 3.0), 
    complex(0.1, 0.1), complex(4.0, 5.0), complex(4.0, 5.0), complex(4.0, 5.0), complex(4.0, 5.0), 
    complex(4.0, 5.0), complex(4.0, 5.0), complex(4.0, 5.0), complex(-0.16, -0.37), complex(6.0, 7.0), 
    complex(6.0, 7.0), complex(6.0, 7.0), complex(6.0, 7.0), complex(6.0, 7.0), complex(6.0, 7.0), 
    complex(6.0, 7.0), complex(-0.17, -0.19), complex(8.0, 9.0), complex(0.13, -0.39), complex(2.0, 5.0), 
    complex(2.0, 5.0), complex(2.0, 5.0), complex(2.0, 5.0), complex(2.0, 5.0), complex(0.11, -0.03), 
    complex(3.0, 6.0), complex(-0.17, 0.46), complex(4.0, 7.0), complex(-0.17, -0.19), complex(7.0, 2.0), 
    complex(7.0, 2.0), complex(7.0, 2.0), complex(0.19, -0.17), complex(5.0, 8.0), complex(0.32, 0.09), 
    complex(6.0, 9.0), complex(0.23, -0.24), complex(8.0, 3.0), complex(0.18, 0.01), complex(9.0, 4.0)]
CTRUE6 = [complex(0.1, 0.1), complex(1.0, 2.0), complex(1.0, 2.0), complex(1.0, 2.0), complex(1.0, 2.0), 
    complex(1.0, 2.0), complex(1.0, 2.0), complex(1.0, 2.0), complex(0.09, -0.12), complex(3.0, 4.0), 
    complex(3.0, 4.0), complex(3.0, 4.0), complex(3.0, 4.0), complex(3.0, 4.0), complex(3.0, 4.0), 
    complex(3.0, 4.0), complex(0.03, -0.09), complex(0.15, -0.03), complex(5.0, 6.0), complex(5.0, 6.0), 
    complex(5.0, 6.0), complex(5.0, 6.0), complex(5.0, 6.0), complex(5.0, 6.0), complex(0.03, 0.03), 
    complex(-0.18, 0.03), complex(0.03, -0.09), complex(7.0, 8.0), complex(7.0, 8.0), complex(7.0, 8.0), 
    complex(7.0, 8.0), complex(7.0, 8.0), complex(0.09, 0.03), complex(0.03, 0.12), complex(0.12, 0.03), 
    complex(0.03, 0.06), complex(2.0, 3.0), complex(2.0, 3.0), complex(2.0, 3.0), complex(2.0, 3.0), 
    complex(0.1, 0.1), complex(4.0, 5.0), complex(4.0, 5.0), complex(4.0, 5.0), complex(4.0, 5.0), 
    complex(4.0, 5.0), complex(4.0, 5.0), complex(4.0, 5.0), complex(0.09, -0.12), complex(6.0, 7.0), 
    complex(6.0, 7.0), complex(6.0, 7.0), complex(6.0, 7.0), complex(6.0, 7.0), complex(6.0, 7.0), 
    complex(6.0, 7.0), complex(0.03, -0.09), complex(8.0, 9.0), complex(0.15, -0.03), complex(2.0, 5.0), 
    complex(2.0, 5.0), complex(2.0, 5.0), complex(2.0, 5.0), complex(2.0, 5.0), complex(0.03, 0.03), 
    complex(3.0, 6.0), complex(-0.18, 0.03), complex(4.0, 7.0), complex(0.03, -0.09), complex(7.0, 2.0), 
    complex(7.0, 2.0), complex(7.0, 2.0), complex(0.09, 0.03), complex(5.0, 8.0), complex(0.03, 0.12), 
    complex(6.0, 9.0), complex(0.12, 0.03), complex(8.0, 3.0), complex(0.03, 0.06), complex(9.0, 4.0)]

def check1(_SFAC, _DFAC, _KPRINT):
    """(UNKNOWN)"""
    SFAC = _SFAC[0][_SFAC[1]]
    DFAC = _DFAC[0][_DFAC[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    JUMP = NP1 = LEN = I = 0
    STEMP = 0.0
    DX = [0.0]*308
    STRUE = [0.0]*308
    SX = [0.0]*308
    CX = [complex(0.0, 0.0)]*308
    _j = 0
    JUMP = C_COMBLA[1] - 25
    _r1 = range(1, 3)
    for C_COMBLA[3] in _r1:
        for NP1 in range(1, 6):
            _p2 = 0
            while True:
                if _p2 == 0:
                    C_COMBLA[2] = NP1 - 1
                    LEN = 2*max(C_COMBLA[2], 1)
                    for I in range(1, LEN + 1):
                        SX[I-1] = DV[I+NP1*8+C_COMBLA[3]*40-49]
                        DX[I-1] = DV[I+NP1*8+C_COMBLA[3]*40-49]
                        CX[I-1] = CV[I+NP1*8+C_COMBLA[3]*40-49]
                    _t3 = JUMP
                    if _t3 == 1:
                        _p2 = 260
                        continue
                    if _t3 == 2:
                        _p2 = 270
                        continue
                    if _t3 == 3:
                        _p2 = 280
                        continue
                    if _t3 == 4:
                        _p2 = 290
                        continue
                    if _t3 == 5:
                        _p2 = 300
                        continue
                    if _t3 == 6:
                        _p2 = 310
                        continue
                    if _t3 == 7:
                        _p2 = 320
                        continue
                    if _t3 == 8:
                        _p2 = 330
                        continue
                    if _t3 == 9:
                        _p2 = 340
                        continue
                    if _t3 == 10:
                        _p2 = 350
                        continue
                    if _t3 == 11:
                        _p2 = 360
                        continue
                    if _t3 == 12:
                        _p2 = 370
                        continue
                    if _t3 == 13:
                        _p2 = 380
                        continue
                    _p2 = 260
                if _p2 == 260:
                    STEMP = DTRUE1[NP1-1]
                    stest(([1], 0), ([snrm2((C_COMBLA, 2), (SX, 0), (C_COMBLA, 3))], 0), ([STEMP], 0), ([STEMP], 0), _SFAC, _KPRINT)
                    _j = 500
                    break
                if _p2 == 270:
                    dtest(([1], 0), ([dnrm2((C_COMBLA, 2), (DX, 0), (C_COMBLA, 3))], 0), (DTRUE1, NP1-1), (DTRUE1, NP1-1), _DFAC, _KPRINT)
                    _j = 500
                    break
                if _p2 == 280:
                    stest(([1], 0), ([scnrm2((C_COMBLA, 2), (CX, 0), (C_COMBLA, 3))], 0), (STRUE2, NP1-1), (STRUE2, NP1-1), _SFAC, _KPRINT)
                    _j = 500
                    break
                if _p2 == 290:
                    STEMP = DTRUE3[NP1-1]
                    stest(([1], 0), ([sasum((C_COMBLA, 2), (SX, 0), (C_COMBLA, 3))], 0), ([STEMP], 0), ([STEMP], 0), _SFAC, _KPRINT)
                    _j = 500
                    break
                if _p2 == 300:
                    dtest(([1], 0), ([dasum((C_COMBLA, 2), (DX, 0), (C_COMBLA, 3))], 0), (DTRUE3, NP1-1), (DTRUE3, NP1-1), _DFAC, _KPRINT)
                    _j = 500
                    break
                if _p2 == 310:
                    stest(([1], 0), ([scasum((C_COMBLA, 2), (CX, 0), (C_COMBLA, 3))], 0), (STRUE4, NP1-1), (STRUE4, NP1-1), _SFAC, _KPRINT)
                    _j = 500
                    break
                if _p2 == 320:
                    sscal((C_COMBLA, 2), ([SA], 0), (SX, 0), (C_COMBLA, 3))
                    for I in range(1, LEN + 1):
                        STRUE[I-1] = DTRUE5[I+NP1*8+C_COMBLA[3]*40-49]
                    stest(([LEN], 0), (SX, 0), (STRUE, 0), (STRUE, 0), _SFAC, _KPRINT)
                    _j = 500
                    break
                if _p2 == 330:
                    dscal((C_COMBLA, 2), ([DA], 0), (DX, 0), (C_COMBLA, 3))
                    dtest(([LEN], 0), (DX, 0), (DTRUE5, NP1*8+C_COMBLA[3]*40-48), (DTRUE5, NP1*8+C_COMBLA[3]*40-48), _DFAC, _KPRINT)
                    _j = 500
                    break
                if _p2 == 340:
                    cscal((C_COMBLA, 2), ([CA], 0), (CX, 0), (C_COMBLA, 3))
                    stest(([2*LEN], 0), _rview(CX, 0), _rview(CTRUE5, NP1*8+C_COMBLA[3]*40-48), _rview(CTRUE5, NP1*8+C_COMBLA[3]*40-48), _SFAC, _KPRINT)
                    _j = 500
                    break
                if _p2 == 350:
                    csscal((C_COMBLA, 2), ([SA], 0), (CX, 0), (C_COMBLA, 3))
                    stest(([2*LEN], 0), _rview(CX, 0), _rview(CTRUE6, NP1*8+C_COMBLA[3]*40-48), _rview(CTRUE6, NP1*8+C_COMBLA[3]*40-48), _SFAC, _KPRINT)
                    _j = 500
                    break
                if _p2 == 360:
                    itest(([1], 0), ([isamax((C_COMBLA, 2), (SX, 0), (C_COMBLA, 3))], 0), (ITRUE2, NP1-1), _KPRINT)
                    _j = 500
                    break
                if _p2 == 370:
                    itest(([1], 0), ([idamax((C_COMBLA, 2), (DX, 0), (C_COMBLA, 3))], 0), (ITRUE2, NP1-1), _KPRINT)
                    _j = 500
                    break
                if _p2 == 380:
                    itest(([1], 0), ([icamax((C_COMBLA, 2), (CX, 0), (C_COMBLA, 3))], 0), (ITRUE3, NP1-1), _KPRINT)
                break
            if _j:
                _j = 0; continue
    else: C_COMBLA[3] = _r1.start + len(_r1)*_r1.step
    return
