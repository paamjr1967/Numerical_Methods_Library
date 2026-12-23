from .._rt import _io, _pow
from .cdf import cdf
from ..routines.cdriv1 import cdriv1
from ..routines.cdriv2 import cdriv2
from ..routines.cdriv3 import cdriv3
from ..routines.r1mach import r1mach
from ..routines.xerclr import xerclr

EWT = [1e-05]

def cdqck(_LUN, _KPRINT, _IPASS):
    """Quick check for SLATEC routines CDRIV1, CDRIV2 and CDRIV3."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    EPS_ = [0.0]
    T_ = [0.0]
    IERFLG_ = [0]
    MSTATE_ = [0]
    NSTATE_ = [0]
    TOUT = 0.0
    LENIW = LENIWX = LENW = LENWX = MINT = NDE = NFE = NJE = NSTEP = NX = 0
    ALFA = complex(0.0, 0.0)
    WORK = [complex(0.0, 0.0)]*642
    Y = [complex(0.0, 0.0)]*304
    IWORK = [0]*353
    ALFA = complex(1.0, 1.0)
    EPS_[0] = _pow(r1mach(([4], 0)), 1.0/3.0)
    IPASS_[oIPASS] = 1
    Y[3] = ALFA
    T_[0] = 0.0
    Y[0] = complex(10.0)
    Y[1] = complex(0.0)
    Y[2] = complex(10.0)
    TOUT = 10.0
    MSTATE_[0] = 1
    LENW = 342
    cdriv1(([3], 0), (T_, 0), (Y, 0), cdf, ([TOUT], 0), (MSTATE_, 0), (EPS_, 0), (WORK, 0), ([LENW], 0), (IERFLG_, 0))
    NSTEP = int(WORK[LENW-51].real)
    NFE = int(WORK[LENW-50].real)
    NJE = int(WORK[LENW-49].real)
    if MSTATE_[0] == 2:
        if abs(0.620174 - abs(Y[0])) <= _pow(EPS_[0], 2.0/3.0) and abs(0.392232 - abs(Y[1])) <= _pow(EPS_[0], 2.0/3.0) and abs(1.0 - abs(Y[2])) <= _pow(EPS_[0], 2.0/3.0):
            if KPRINT == 2:
                _io.write(LUN, "(' CDRIV1:The solution determined met ',            'the expected values.' //)", [])
            elif KPRINT == 3:
                _io.write(LUN, "(' CDRIV1:The solution determined met ',            'the expected values.')", [])
                _io.write(LUN, "(' The values of results are ')", [])
                _io.write(LUN, '*', [' T ', T_[0]])
                _io.write(LUN, '*', [' Y(1) ', Y[0]])
                _io.write(LUN, '*', [' Y(2) ', Y[1]])
                _io.write(LUN, '*', [' Y(3) ', Y[2]])
                _io.write(LUN, '(/)', [])
        else:
            if KPRINT == 1:
                _io.write(LUN, "(' CDRIV1:The solution determined is not ',         'accurate enough.' //)", [])
            elif KPRINT == 2:
                _io.write(LUN, "(' CDRIV1:The solution determined is not ',         'accurate enough.')", [])
                _io.write(LUN, "(' The values of parameters, results, and ',        'statistical quantities are:')", [])
                _io.write(LUN, '*', [' EPS = ', EPS_[0]])
                _io.write(LUN, '*', [' T ', T_[0]])
                _io.write(LUN, '*', [' Y(1) ', Y[0]])
                _io.write(LUN, '*', [' Y(2) ', Y[1]])
                _io.write(LUN, '*', [' Y(3) ', Y[2]])
                _io.write(LUN, '*', [' Number of steps taken is  ', NSTEP])
                _io.write(LUN, '*', [' Number of evaluations of the right hand side is  ', NFE])
                _io.write(LUN, '*', [' Number of evaluations of the Jacobian matrix is  ', NJE])
                _io.write(LUN, '(/)', [])
            IPASS_[oIPASS] = 0
    else:
        if KPRINT == 1:
            _io.write(LUN, "(' While using CDRIV1, a solution was not ',        'obtained.' //)", [])
        elif KPRINT >= 2:
            _io.write(LUN, "(' While using CDRIV1, a solution was not ',        'obtained.')", [])
            _io.write(LUN, "(' The values of parameters, results, and ',        'statistical quantities are:')", [])
            _io.write(LUN, '*', [' MSTATE = ', MSTATE_[0], ', Error number = ', IERFLG_[0]])
            _io.write(LUN, '*', [' N ', 3, ', EPS ', EPS_[0], ', LENW ', LENW])
            _io.write(LUN, '*', [' T ', T_[0]])
            _io.write(LUN, '*', [' Y(1) ', Y[0]])
            _io.write(LUN, '*', [' Y(2) ', Y[1]])
            _io.write(LUN, '*', [' Y(3) ', Y[2]])
            _io.write(LUN, '*', [' Number of steps taken is  ', NSTEP])
            _io.write(LUN, '*', [' Number of evaluations of the right hand side is  ', NFE])
            _io.write(LUN, '*', [' Number of evaluations of the Jacobian matrix is  ', NJE])
            _io.write(LUN, '(/)', [])
        IPASS_[oIPASS] = 0
    xerclr()
    NX = 201
    T_[0] = 0.0
    Y[0] = complex(10.0)
    Y[1] = complex(0.0)
    Y[2] = complex(10.0)
    Y[3] = ALFA
    TOUT = 10.0
    MSTATE_[0] = 1
    LENW = 342
    cdriv1(([NX], 0), (T_, 0), (Y, 0), cdf, ([TOUT], 0), (MSTATE_, 0), (EPS_, 0), (WORK, 0), ([LENW], 0), (IERFLG_, 0))
    if IERFLG_[0] == 21:
        if KPRINT == 2:
            _io.write(LUN, "(' CDRIV1:An invalid parameter has been ',          'correctly detected.' //)", [])
        elif KPRINT == 3:
            _io.write(LUN, "(' CDRIV1:An invalid parameter has been ',          'correctly detected.')", [])
            _io.write(LUN, '*', [' The value of N was set to ', NX])
            _io.write(LUN, '*', [' MSTATE = ', MSTATE_[0], ', Error number = ', IERFLG_[0]])
            _io.write(LUN, '(/)', [])
    else:
        if KPRINT == 1:
            _io.write(LUN, "(' CDRIV1:An invalid parameter has not ',           'been correctly detected.' //)", [])
        elif KPRINT >= 2:
            _io.write(LUN, "(' CDRIV1:An invalid parameter has not ',           'been correctly detected.')", [])
            _io.write(LUN, '*', [' The value of N was set to ', NX])
            _io.write(LUN, '*', [' MSTATE = ', MSTATE_[0], ', Error number = ', IERFLG_[0]])
            _io.write(LUN, "(' The values of parameters, results, and ',        'statistical quantities are:')", [])
            _io.write(LUN, '*', [' EPS ', EPS_[0], ', LENW ', LENW])
            _io.write(LUN, '*', [' T ', T_[0]])
            _io.write(LUN, '*', [' Y(1) ', Y[0]])
            _io.write(LUN, '*', [' Y(2) ', Y[1]])
            _io.write(LUN, '*', [' Y(3) ', Y[2]])
            _io.write(LUN, '*', [' Number of steps taken is  ', NSTEP])
            _io.write(LUN, '*', [' Number of evaluations of the right hand side is  ', NFE])
            _io.write(LUN, '*', [' Number of evaluations of the Jacobian matrix is  ', NJE])
            _io.write(LUN, '(/)', [])
        IPASS_[oIPASS] = 0
    xerclr()
    T_[0] = 0.0
    Y[0] = complex(10.0)
    Y[1] = complex(0.0)
    Y[2] = complex(10.0)
    Y[3] = ALFA
    MSTATE_[0] = 1
    TOUT = 10.0
    MINT = 1
    LENW = 298
    LENIW = 50
    cdriv2(([3], 0), (T_, 0), (Y, 0), cdf, ([TOUT], 0), (MSTATE_, 0), ([0], 0), (EPS_, 0), (EWT, 0), ([MINT], 0), (WORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0), cdf, (IERFLG_, 0))
    NSTEP = IWORK[2]
    NFE = IWORK[3]
    NJE = IWORK[4]
    if MSTATE_[0] == 2:
        if abs(0.620174 - abs(Y[0])) <= _pow(EPS_[0], 2.0/3.0) and abs(0.392232 - abs(Y[1])) <= _pow(EPS_[0], 2.0/3.0) and abs(1.0 - abs(Y[2])) <= _pow(EPS_[0], 2.0/3.0):
            if KPRINT == 2:
                _io.write(LUN, "(' CDRIV2:The solution determined met ',            'the expected values.' //)", [])
            elif KPRINT == 3:
                _io.write(LUN, "(' CDRIV2:The solution determined met ',            'the expected values.')", [])
                _io.write(LUN, "(' The values of results are ')", [])
                _io.write(LUN, '*', [' T ', T_[0]])
                _io.write(LUN, '*', [' Y(1) ', Y[0]])
                _io.write(LUN, '*', [' Y(2) ', Y[1]])
                _io.write(LUN, '*', [' Y(3) ', Y[2]])
                _io.write(LUN, '(/)', [])
        else:
            if KPRINT == 1:
                _io.write(LUN, "(' CDRIV2:The solution determined is not ',         'accurate enough. //')", [])
            elif KPRINT == 2:
                _io.write(LUN, "(' CDRIV2:The solution determined is not ',         'accurate enough.')", [])
                _io.write(LUN, "(' The values of parameters, results, and ',        'statistical quantities are:')", [])
                _io.write(LUN, '*', [' EPS = ', EPS_[0], ', EWT = ', *EWT[0:1]])
                _io.write(LUN, '*', [' T ', T_[0]])
                _io.write(LUN, '*', [' Y(1) ', Y[0]])
                _io.write(LUN, '*', [' Y(2) ', Y[1]])
                _io.write(LUN, '*', [' Y(3) ', Y[2]])
                _io.write(LUN, '*', [' Number of steps taken is  ', NSTEP])
                _io.write(LUN, '*', [' Number of evaluations of the right hand side is  ', NFE])
                _io.write(LUN, '*', [' Number of evaluations of the Jacobian matrix is  ', NJE])
                _io.write(LUN, '(/)', [])
            IPASS_[oIPASS] = 0
    else:
        if KPRINT == 1:
            _io.write(LUN, "(' While using CDRIV2, a solution was not ',        'obtained.' //)", [])
        elif KPRINT >= 2:
            _io.write(LUN, "(' While using CDRIV2, a solution was not ',        'obtained.')", [])
            _io.write(LUN, '*', [' MSTATE = ', MSTATE_[0], ', Error number = ', IERFLG_[0]])
            _io.write(LUN, "(' The values of parameters, results, and ',        'statistical quantities are:')", [])
            _io.write(LUN, '*', [' EPS = ', EPS_[0], ', EWT ', *EWT[0:1]])
            _io.write(LUN, '*', [' MINT = ', MINT, ', LENW ', LENW, ', LENIW ', LENIW])
            _io.write(LUN, '*', [' T ', T_[0]])
            _io.write(LUN, '*', [' Y(1) ', Y[0]])
            _io.write(LUN, '*', [' Y(2) ', Y[1]])
            _io.write(LUN, '*', [' Y(3) ', Y[2]])
            _io.write(LUN, '*', [' Number of steps taken is  ', NSTEP])
            _io.write(LUN, '*', [' Number of evaluations of the right hand side is  ', NFE])
            _io.write(LUN, '*', [' Number of evaluations of the Jacobian matrix is  ', NJE])
            _io.write(LUN, '(/)', [])
        IPASS_[oIPASS] = 0
    xerclr()
    T_[0] = 0.0
    Y[0] = complex(10.0)
    Y[1] = complex(0.0)
    Y[2] = complex(10.0)
    Y[3] = ALFA
    TOUT = 10.0
    MSTATE_[0] = 1
    MINT = 1
    LENWX = 1
    LENIW = 50
    cdriv2(([3], 0), (T_, 0), (Y, 0), cdf, ([TOUT], 0), (MSTATE_, 0), ([0], 0), (EPS_, 0), (EWT, 0), ([MINT], 0), (WORK, 0), ([LENWX], 0), (IWORK, 0), ([LENIW], 0), cdf, (IERFLG_, 0))
    if IERFLG_[0] == 32:
        if KPRINT == 2:
            _io.write(LUN, "(' CDRIV2:An invalid parameter has been ',          'correctly detected.' //)", [])
        elif KPRINT == 3:
            _io.write(LUN, "(' CDRIV2:An invalid parameter has been ',          'correctly detected.')", [])
            _io.write(LUN, '*', [' The value of LENW was set to ', LENWX])
            _io.write(LUN, '*', [' MSTATE = ', MSTATE_[0], ', Error number = ', IERFLG_[0]])
            _io.write(LUN, '(/)', [])
    else:
        if KPRINT == 1:
            _io.write(LUN, "(' CDRIV2:An invalid parameter has not ',           'been correctly detected.' //)", [])
        elif KPRINT >= 2:
            _io.write(LUN, "(' CDRIV2:An invalid parameter has not ',           'been correctly detected.')", [])
            _io.write(LUN, '*', [' The value of LENW was set to ', LENWX])
            _io.write(LUN, '*', [' MSTATE = ', MSTATE_[0], ', Error number = ', IERFLG_[0]])
            _io.write(LUN, "(' The values of parameters, results, and ',        'statistical quantities are:')", [])
            _io.write(LUN, '*', [' EPS ', EPS_[0], ', MINT ', MINT, ', LENW ', LENW, ', LENIW ', LENIW])
            _io.write(LUN, '*', [' T ', T_[0]])
            _io.write(LUN, '*', [' Y(1) ', Y[0]])
            _io.write(LUN, '*', [' Y(2) ', Y[1]])
            _io.write(LUN, '*', [' Y(3) ', Y[2]])
            _io.write(LUN, '*', [' Number of steps taken is  ', NSTEP])
            _io.write(LUN, '*', [' Number of evaluations of the right hand side is  ', NFE])
            _io.write(LUN, '*', [' Number of evaluations of the Jacobian matrix is  ', NJE])
            _io.write(LUN, '(/)', [])
        IPASS_[oIPASS] = 0
    xerclr()
    T_[0] = 0.0
    Y[0] = complex(10.0)
    Y[1] = complex(0.0)
    Y[2] = complex(10.0)
    Y[3] = ALFA
    NSTATE_[0] = 1
    TOUT = 10.0
    MINT = 2
    LENW = 301
    LENIW = 53
    cdriv3(([3], 0), (T_, 0), (Y, 0), cdf, (NSTATE_, 0), ([TOUT], 0), ([1], 0), ([0], 0), (EPS_, 0), (EWT, 0), ([3], 0), ([MINT], 0), ([5], 0), ([0], 0), ([2], 0), ([2], 0), ([5], 0), ([15.0], 0), (WORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0), cdf, cdf, ([NDE], 0), ([1000], 0), cdf, cdf, (IERFLG_, 0))
    NSTEP = IWORK[2]
    NFE = IWORK[3]
    NJE = IWORK[4]
    if NSTATE_[0] == 2:
        if abs(0.620174 - abs(Y[0])) <= _pow(EPS_[0], 2.0/3.0) and abs(0.392232 - abs(Y[1])) <= _pow(EPS_[0], 2.0/3.0) and abs(1.0 - abs(Y[2])) <= _pow(EPS_[0], 2.0/3.0):
            if KPRINT == 2:
                _io.write(LUN, "(' CDRIV3:The solution determined met ',            'the expected values.' //)", [])
            elif KPRINT == 3:
                _io.write(LUN, "(' CDRIV3:The solution determined met ',            'the expected values.')", [])
                _io.write(LUN, "(' The values of results are ')", [])
                _io.write(LUN, '*', [' T ', T_[0]])
                _io.write(LUN, '*', [' Y(1) ', Y[0]])
                _io.write(LUN, '*', [' Y(2) ', Y[1]])
                _io.write(LUN, '*', [' Y(3) ', Y[2]])
                _io.write(LUN, '(/)', [])
        else:
            if KPRINT == 1:
                _io.write(LUN, "(' CDRIV3:The solution determined is not ',         'accurate enough.' //)", [])
            elif KPRINT >= 2:
                _io.write(LUN, "(' CDRIV3:The solution determined is not ',         'accurate enough.')", [])
                _io.write(LUN, "(' The values of parameters, results, and ',        'statistical quantities are:')", [])
                _io.write(LUN, '*', [' EPS = ', EPS_[0], ', EWT = ', *EWT[0:1], ', IERROR = ', 3])
                _io.write(LUN, '*', [' MINT = ', MINT, ', MITER = ', 5, ', IMPL = ', 0])
                _io.write(LUN, '*', [' T ', T_[0]])
                _io.write(LUN, '*', [' Y(1) ', Y[0]])
                _io.write(LUN, '*', [' Y(2) ', Y[1]])
                _io.write(LUN, '*', [' Y(3) ', Y[2]])
                _io.write(LUN, '*', [' Number of steps taken is  ', NSTEP])
                _io.write(LUN, '*', [' Number of evaluations of the right hand side is  ', NFE])
                _io.write(LUN, '*', [' Number of evaluations of the Jacobian matrix is  ', NJE])
                _io.write(LUN, '(/)', [])
            IPASS_[oIPASS] = 0
    else:
        if KPRINT == 1:
            _io.write(LUN, "(' While using CDRIV3, a solution was not ',        'obtained.' //)", [])
        elif KPRINT >= 2:
            _io.write(LUN, "(' While using CDRIV3, a solution was not ',        'obtained.')", [])
            _io.write(LUN, '*', [' MSTATE = ', MSTATE_[0], ', Error number = ', IERFLG_[0]])
            _io.write(LUN, "(' The values of parameters, results, and ',        'statistical quantities are:')", [])
            _io.write(LUN, '*', [' EPS = ', EPS_[0], ', EWT = ', *EWT[0:1], ', IERROR = ', 3])
            _io.write(LUN, '*', [' MINT = ', MINT, ', MITER = ', 5, ', IMPL = ', 0])
            _io.write(LUN, '*', [' T ', T_[0]])
            _io.write(LUN, '*', [' Y(1) ', Y[0]])
            _io.write(LUN, '*', [' Y(2) ', Y[1]])
            _io.write(LUN, '*', [' Y(3) ', Y[2]])
            _io.write(LUN, '*', [' Number of steps taken is  ', NSTEP])
            _io.write(LUN, '*', [' Number of evaluations of the right hand side is  ', NFE])
            _io.write(LUN, '*', [' Number of evaluations of the Jacobian matrix is  ', NJE])
            _io.write(LUN, '(/)', [])
        IPASS_[oIPASS] = 0
    xerclr()
    T_[0] = 0.0
    Y[0] = complex(10.0)
    Y[1] = complex(0.0)
    Y[2] = complex(10.0)
    Y[3] = ALFA
    NSTATE_[0] = 1
    TOUT = 10.0
    MINT = 2
    LENW = 301
    LENIWX = 1
    cdriv3(([3], 0), (T_, 0), (Y, 0), cdf, (NSTATE_, 0), ([TOUT], 0), ([1], 0), ([0], 0), (EPS_, 0), (EWT, 0), ([3], 0), ([MINT], 0), ([5], 0), ([0], 0), ([2], 0), ([2], 0), ([5], 0), ([15.0], 0), (WORK, 0), ([LENW], 0), (IWORK, 0), ([LENIWX], 0), cdf, cdf, ([NDE], 0), ([1000], 0), cdf, cdf, (IERFLG_, 0))
    if IERFLG_[0] == 33:
        if KPRINT == 2:
            _io.write(LUN, "(' CDRIV3:An invalid parameter has been ',          'correctly detected.' //)", [])
        elif KPRINT == 3:
            _io.write(LUN, "(' CDRIV3:An invalid parameter has been ',          'correctly detected.')", [])
            _io.write(LUN, '*', [' The value of LENIW was set to ', LENIWX])
            _io.write(LUN, '*', [' NSTATE = ', NSTATE_[0], ', Error number = ', IERFLG_[0]])
            _io.write(LUN, '(/)', [])
    else:
        if KPRINT == 1:
            _io.write(LUN, "(' CDRIV3:An invalid parameter has not ',           'been correctly detected.' //)", [])
        elif KPRINT >= 2:
            _io.write(LUN, "(' CDRIV3:An invalid parameter has not ',           'been correctly detected.')", [])
            _io.write(LUN, '*', [' The value of LENIW was set to ', LENIWX])
            _io.write(LUN, '*', [' NSTATE = ', NSTATE_[0], ', Error number = ', IERFLG_[0]])
            _io.write(LUN, "(' The values of parameters, results, and ',        'statistical quantities are:')", [])
            _io.write(LUN, '*', [' EPS = ', EPS_[0], ', EWT = ', *EWT[0:1], ', IERROR = ', 3])
            _io.write(LUN, '*', [' MINT = ', MINT, ', MITER = ', 5, ', IMPL = ', 0])
            _io.write(LUN, '*', [' T ', T_[0]])
            _io.write(LUN, '*', [' Y(1) ', Y[0]])
            _io.write(LUN, '*', [' Y(2) ', Y[1]])
            _io.write(LUN, '*', [' Y(3) ', Y[2]])
            _io.write(LUN, '*', [' Number of steps taken is  ', NSTEP])
            _io.write(LUN, '*', [' Number of evaluations of the right hand side is  ', NFE])
            _io.write(LUN, '*', [' Number of evaluations of the Jacobian matrix is  ', NJE])
            _io.write(LUN, '(/)', [])
        IPASS_[oIPASS] = 0
    xerclr()
    return
