from .._rt import _io, sin
from ..routines.d1mach import d1mach
from ..routines.dbfqad import dbfqad
from ..routines.dbint4 import dbint4
from ..routines.dbintk import dbintk
from ..routines.dbspdr import dbspdr
from ..routines.dbspev import dbspev
from ..routines.dbsppp import dbsppp
from ..routines.dbspvd import dbspvd
from ..routines.dbspvn import dbspvn
from ..routines.dbsqad import dbsqad
from ..routines.dbvalu import dbvalu
from .dfb import dfb
from ..routines.dintrv import dintrv
from ..routines.dpfqad import dpfqad
from ..routines.dppqad import dppqad
from ..routines.dppval import dppval
from ..routines.numxer import numxer
from ..routines.xerclr import xerclr
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

def dbspck(_LUN, _KPRINT, _IPASS):
    """Quick check for the B-Spline package."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    ATOL_ = [0.0]
    BQUAD_ = [0.0]
    PQUAD_ = [0.0]
    QUAD_ = [0.0]
    TOL_ = [0.0]
    IERR_ = [0]
    ILEFT_ = [0]
    ILO_ = [0]
    INBV_ = [0]
    INEV_ = [0]
    INPPV_ = [0]
    IWORK_ = [0]
    K_ = [0]
    KK_ = [0]
    KONTRL_ = [0]
    LXI_ = [0]
    MFLAG_ = [0]
    N_ = [0]
    NERR_ = [0]
    NN_ = [0]
    BV = DEN = DN = ER = FBCL = FBCR = PI = SPV = X1 = X2 = XL = XX = 0.0
    I = IBCL = IBCR = ID = IKNT = J = JHIGH = JJ = KNT = KNTOPT = LDC = LDCC = 0
    NDATA = NMK = 0
    FATAL = False
    ADIF = [0.0]*352
    BC = [0.0]*313
    C = [0.0]*340
    CC = [0.0]*316
    Q = [0.0]*303
    QQ = [0.0]*377
    QSAVE = [0.0]*302
    SV = [0.0]*304
    T = [0.0]*317
    W = [0.0]*365
    X = [0.0]*311
    XI = [0.0]*311
    Y = [0.0]*311
    if KPRINT >= 2:
        _io.write(LUN, "'1 QUICK CHECK FOR SPLINE ROUTINES',//", [])
    IPASS_[oIPASS] = 1
    PI = 3.141592653589793
    TOL_[0] = 1000.0*max(d1mach(([4], 0)), 1e-18)
    NDATA = 11
    DEN = float(NDATA - 1)
    for I in range(1, NDATA + 1):
        X[I-1] = (I - 1)/DEN
        Y[I-1] = sin(PI*X[I-1])
    X[2] = 2.0/DEN
    Y[2] = sin(PI*X[2])
    for IKNT in range(1, 3):
        KNT = 3 - IKNT
        IBCL = 1
        IBCR = 2
        FBCL = PI
        FBCR = 0.0
        dbint4((X, 0), (Y, 0), ([NDATA], 0), ([IBCL], 0), ([IBCR], 0), ([FBCL], 0), ([FBCR], 0), ([KNT], 0), (T, 0), (BC, 0), (N_, 0), (K_, 0), (W, 0))
        INBV_[0] = 1
        for I in range(1, NDATA + 1):
            XX = X[I-1]
            BV = dbvalu((T, 0), (BC, 0), (N_, 0), (K_, 0), ([0], 0), ([XX], 0), (INBV_, 0), (W, 0))
            ER = abs(Y[I-1] - BV)
            if ER > TOL_[0]:
                IPASS_[oIPASS] = 0
                if KPRINT >= 2:
                    _io.write(LUN, "' ERROR TEST FOR INTERPOLATION BY DBINT4 NOT SATISFIED'", [])
        INBV_[0] = 1
        BV = dbvalu((T, 0), (BC, 0), (N_, 0), (K_, 0), ([1], 0), (X, 0), (INBV_, 0), (W, 0))
        ER = abs(PI - BV)
        if ER > TOL_[0]:
            IPASS_[oIPASS] = 0
            if KPRINT >= 2:
                _io.write(LUN, "' ERROR TEST FOR INTERPOLATION BY DBINT4 NOT SATISFIED ',         'BY FIRST DERIVATIVE'", [])
        BV = dbvalu((T, 0), (BC, 0), (N_, 0), (K_, 0), ([2], 0), (X, NDATA-1), (INBV_, 0), (W, 0))
        ER = abs(BV)
        if ER > TOL_[0]:
            IPASS_[oIPASS] = 0
            if KPRINT >= 2:
                _io.write(LUN, "' ERROR TEST FOR INTERPOLATION BY DBINT4 NOT SATISFIED ',         'BY SECOND DERIVATIVE'", [])
        X1 = X[0]
        X2 = X[NDATA-1]
        dbsqad((T, 0), (BC, 0), (N_, 0), (K_, 0), ([X1], 0), ([X2], 0), (BQUAD_, 0), (W, 0))
        LDC = 4
        dbsppp((T, 0), (BC, 0), (N_, 0), (K_, 0), ([LDC], 0), (C, 0), (XI, 0), (LXI_, 0), (W, 0))
        dppqad(([LDC], 0), (C, 0), (XI, 0), (LXI_, 0), (K_, 0), ([X1], 0), ([X2], 0), (Q, 0))
        dbfqad(dfb, (T, 0), (BC, 0), (N_, 0), (K_, 0), ([0], 0), ([X1], 0), ([X2], 0), (TOL_, 0), (Q, 1), (IERR_, 0), (W, 0))
        dpfqad(dfb, ([LDC], 0), (C, 0), (XI, 0), (LXI_, 0), (K_, 0), ([0], 0), ([X1], 0), ([X2], 0), (TOL_, 0), (Q, 2), (IERR_, 0))
        for I in range(1, 4):
            ER = abs(BQUAD_[0] - Q[I-1])
            if ER > TOL_[0]:
                IPASS_[oIPASS] = 0
                if KPRINT >= 2:
                    _io.write(LUN, "' ERROR IN QUADRATURE CHECKS'", [])
        QSAVE[KNT-1] = BQUAD_[0]
    ER = abs(QSAVE[0] - QSAVE[1])
    if ER > TOL_[0]:
        IPASS_[oIPASS] = 0
        if KPRINT >= 2:
            _io.write(LUN, "' ERROR IN QUADRATURE CHECK USING TWO SETS OF KNOTS'", [])
    dbspdr((T, 0), (BC, 0), (N_, 0), (K_, 0), (K_, 0), (ADIF, 0))
    INEV_[0] = 1
    INBV_[0] = 1
    INPPV_[0] = 1
    ILO_[0] = 1
    for I in range(1, 7):
        XX = X[I + I-2]
        dbspev((T, 0), (ADIF, 0), (N_, 0), (K_, 0), (K_, 0), ([XX], 0), (INEV_, 0), (SV, 0), (W, 0))
        ATOL_[0] = TOL_[0]
        for J in range(1, K_[0] + 1):
            SPV = dbvalu((T, 0), (BC, 0), (N_, 0), (K_, 0), ([J - 1], 0), ([XX], 0), (INBV_, 0), (W, 0))
            ER = abs(SPV - SV[J-1])
            X2 = abs(SV[J-1])
            if X2 > 1.0:
                ER = ER/X2
            if ER > ATOL_[0]:
                IPASS_[oIPASS] = 0
                if KPRINT >= 2:
                    _io.write(LUN, "' COMPARISONS FROM DBSPEV AND DBVALU DO NOT AGREE'", [])
            ATOL_[0] = 10.0*ATOL_[0]
        ATOL_[0] = TOL_[0]
        for J in range(1, K_[0] + 1):
            SPV = dppval(([LDC], 0), (C, 0), (XI, 0), (LXI_, 0), (K_, 0), ([J - 1], 0), ([XX], 0), (INPPV_, 0))
            ER = abs(SPV - SV[J-1])
            X2 = abs(SV[J-1])
            if X2 > 1.0:
                ER = ER/X2
            if ER > ATOL_[0]:
                IPASS_[oIPASS] = 0
                if KPRINT >= 2:
                    _io.write(LUN, "' COMPARISONS FROM DBSPEV AND DPPVAL DO NOT AGREE'", [])
            ATOL_[0] = 10.0*ATOL_[0]
        ATOL_[0] = TOL_[0]
        LDCC = 4
        X1 = XX
        if I + I - 1 == NDATA:
            X1 = T[N_[0]-1]
        NN_[0] = N_[0] + K_[0]
        dintrv((T, 0), (NN_, 0), ([X1], 0), (ILO_, 0), (ILEFT_, 0), (MFLAG_, 0))
        for J in range(1, K_[0] + 1):
            dbspvd((T, 0), (K_, 0), ([J], 0), ([XX], 0), (ILEFT_, 0), ([LDCC], 0), (CC, 0), (W, 0))
            ER = 0.0
            for JJ in range(1, K_[0] + 1):
                ER = ER + BC[ILEFT_[0] - K_[0] + JJ-1]*CC[JJ+J*4-5]
            ER = abs(ER - SV[J-1])
            X2 = abs(SV[J-1])
            if X2 > 1.0:
                ER = ER/X2
            if ER > ATOL_[0]:
                IPASS_[oIPASS] = 0
                if KPRINT >= 2:
                    _io.write(LUN, "' COMPARISONS FROM DBSPEV AND DBSPVD DO NOT AGREE'", [])
            ATOL_[0] = 10.0*ATOL_[0]
    _r1 = range(2, 5)
    for K_[0] in _r1:
        N_[0] = NDATA
        NMK = N_[0] - K_[0]
        for I in range(1, K_[0] + 1):
            T[I-1] = X[0]
            T[N_[0] + I-1] = X[N_[0]-1]
        XL = X[N_[0]-1] - X[0]
        DN = float(N_[0] - K_[0] + 1)
        for I in range(1, NMK + 1):
            T[K_[0] + I-1] = X[0] + I*XL/DN
        dbintk((X, 0), (Y, 0), (T, 0), (N_, 0), (K_, 0), (BC, 0), (QQ, 0), (W, 0))
        INBV_[0] = 1
        for I in range(1, N_[0] + 1):
            XX = X[I-1]
            BV = dbvalu((T, 0), (BC, 0), (N_, 0), (K_, 0), ([0], 0), ([XX], 0), (INBV_, 0), (W, 0))
            ER = abs(Y[I-1] - BV)
            if ER > TOL_[0]:
                IPASS_[oIPASS] = 0
                if KPRINT >= 2:
                    _io.write(LUN, "' ERROR TEST FOR INTERPOLATION BY DBINTK NOT SATISFIED'", [])
    else: K_[0] = _r1.start + len(_r1)*_r1.step
    xgetf((KONTRL_, 0))
    if KPRINT <= 2:
        xsetf(([0], 0))
    else:
        xsetf(([1], 0))
    FATAL = False
    xerclr()
    if KPRINT >= 3:
        _io.write(LUN, "/' TRIGGER 52 ERROR CONDITIONS',/", [])
    W[0] = 11.0
    W[1] = 4.0
    W[2] = 2.0
    W[3] = 0.5
    W[4] = 4.0
    ILO_[0] = 1
    INEV_[0] = 1
    INBV_[0] = 1
    dintrv((T, 0), ([N_[0] + 1], 0), (W, 3), (ILO_, 0), (ILEFT_, 0), (MFLAG_, 0))
    for I in range(1, 6):
        W[I-1] = -W[I-1]
        N_[0] = int(W[0])
        K_[0] = int(W[1])
        ID = int(W[2])
        XX = W[3]
        LDC = int(W[4])
        if I <= 4:
            BV = dbvalu((T, 0), (BC, 0), (N_, 0), (K_, 0), ([ID], 0), ([XX], 0), (INBV_, 0), (QQ, 0))
            if numxer((NERR_, 0)) != 2:
                IPASS_[oIPASS] = 0
                FATAL = True
            xerclr()
            dbspev((T, 0), (ADIF, 0), (N_, 0), (K_, 0), ([ID], 0), ([XX], 0), (INEV_, 0), (SV, 0), (QQ, 0))
            if numxer((NERR_, 0)) != 2:
                IPASS_[oIPASS] = 0
                FATAL = True
            xerclr()
            JHIGH = N_[0] - 10
            dbspvn((T, 0), ([JHIGH], 0), (K_, 0), ([ID], 0), ([XX], 0), (ILEFT_, 0), (SV, 0), (QQ, 0), (IWORK_, 0))
            if numxer((NERR_, 0)) != 2:
                IPASS_[oIPASS] = 0
                FATAL = True
            xerclr()
            dbfqad(dfb, (T, 0), (BC, 0), (N_, 0), (K_, 0), ([ID], 0), ([XX], 0), ([X2], 0), (TOL_, 0), (QUAD_, 0), (IERR_, 0), (QQ, 0))
            if numxer((NERR_, 0)) != 2:
                IPASS_[oIPASS] = 0
                FATAL = True
            xerclr()
        if I != 3 and I != 4:
            dbsppp((T, 0), (BC, 0), (N_, 0), (K_, 0), ([LDC], 0), (C, 0), (XI, 0), (LXI_, 0), (QQ, 0))
            if numxer((NERR_, 0)) != 2:
                IPASS_[oIPASS] = 0
                FATAL = True
            xerclr()
        if I <= 3:
            dbspdr((T, 0), (BC, 0), (N_, 0), (K_, 0), ([ID], 0), (ADIF, 0))
            if numxer((NERR_, 0)) != 2:
                IPASS_[oIPASS] = 0
                FATAL = True
            xerclr()
        if I != 3 and I != 5:
            dbsqad((T, 0), (BC, 0), (N_, 0), (K_, 0), ([XX], 0), ([X2], 0), (BQUAD_, 0), (QQ, 0))
            if numxer((NERR_, 0)) != 2:
                IPASS_[oIPASS] = 0
                FATAL = True
            xerclr()
        if I > 1:
            dbspvd((T, 0), (K_, 0), ([ID], 0), ([XX], 0), (ILEFT_, 0), ([LDC], 0), (C, 0), (QQ, 0))
            if numxer((NERR_, 0)) != 2:
                IPASS_[oIPASS] = 0
                FATAL = True
            xerclr()
        if I <= 2:
            dbintk((X, 0), (Y, 0), (T, 0), (N_, 0), (K_, 0), (BC, 0), (QQ, 0), (ADIF, 0))
            if numxer((NERR_, 0)) != 2:
                IPASS_[oIPASS] = 0
                FATAL = True
            xerclr()
        if I != 4:
            KNTOPT = LDC - 2
            IBCL = K_[0] - 2
            dbint4((X, 0), (Y, 0), (N_, 0), ([IBCL], 0), ([ID], 0), ([FBCL], 0), ([FBCR], 0), ([KNTOPT], 0), (T, 0), (BC, 0), (NN_, 0), (KK_, 0), (QQ, 0))
            if numxer((NERR_, 0)) != 2:
                IPASS_[oIPASS] = 0
                FATAL = True
            xerclr()
        W[I-1] = -W[I-1]
    KNTOPT = 1
    X[0] = 1.0
    dbint4((X, 0), (Y, 0), (N_, 0), ([IBCL], 0), ([IBCR], 0), ([FBCL], 0), ([FBCR], 0), ([KNTOPT], 0), (T, 0), (BC, 0), (N_, 0), (K_, 0), (QQ, 0))
    if numxer((NERR_, 0)) != 2:
        IPASS_[oIPASS] = 0
        FATAL = True
    xerclr()
    dbintk((X, 0), (Y, 0), (T, 0), (N_, 0), (K_, 0), (BC, 0), (QQ, 0), (ADIF, 0))
    if numxer((NERR_, 0)) != 2:
        IPASS_[oIPASS] = 0
        FATAL = True
    xerclr()
    X[0] = 0.0
    ATOL_[0] = 1.0
    KNTOPT = 3
    for I in range(1, 4):
        QQ[I-1] = -0.3 + 0.1*(I - 1)
        QQ[I+2] = 1.1 + 0.1*(I - 1)
    QQ[0] = 1.0
    dbint4((X, 0), (Y, 0), ([NDATA], 0), ([1], 0), ([1], 0), ([FBCL], 0), ([FBCR], 0), ([3], 0), (T, 0), (BC, 0), (N_, 0), (K_, 0), (QQ, 0))
    if numxer((NERR_, 0)) != 2:
        IPASS_[oIPASS] = 0
        FATAL = True
    xerclr()
    dbfqad(dfb, (T, 0), (BC, 0), (N_, 0), (K_, 0), ([ID], 0), ([X1], 0), ([X2], 0), (ATOL_, 0), (QUAD_, 0), (IERR_, 0), (QQ, 0))
    if numxer((NERR_, 0)) != 2:
        IPASS_[oIPASS] = 0
        FATAL = True
    xerclr()
    INPPV_[0] = 1
    for I in range(1, 6):
        W[I-1] = -W[I-1]
        LXI_[0] = int(W[0])
        K_[0] = int(W[1])
        ID = int(W[2])
        XX = W[3]
        LDC = int(W[4])
        SPV = dppval(([LDC], 0), (C, 0), (XI, 0), (LXI_, 0), (K_, 0), ([ID], 0), ([XX], 0), (INPPV_, 0))
        if I != 4 and numxer((NERR_, 0)) != 2 or I == 4 and numxer((NERR_, 0)) != 0:
            IPASS_[oIPASS] = 0
            FATAL = True
        xerclr()
        dpfqad(dfb, ([LDC], 0), (C, 0), (XI, 0), (LXI_, 0), (K_, 0), ([ID], 0), ([XX], 0), ([X2], 0), (TOL_, 0), (QUAD_, 0), (IERR_, 0))
        if I != 4 and numxer((NERR_, 0)) != 2 or I == 4 and numxer((NERR_, 0)) != 0:
            IPASS_[oIPASS] = 0
            FATAL = True
        xerclr()
        if I != 3:
            dppqad(([LDC], 0), (C, 0), (XI, 0), (LXI_, 0), (K_, 0), ([XX], 0), ([X2], 0), (PQUAD_, 0))
            if I != 4 and numxer((NERR_, 0)) != 2 or I == 4 and numxer((NERR_, 0)) != 0:
                IPASS_[oIPASS] = 0
                FATAL = True
            xerclr()
        W[I-1] = -W[I-1]
    LDC = int(W[4])
    dpfqad(dfb, ([LDC], 0), (C, 0), (XI, 0), (LXI_, 0), (K_, 0), ([ID], 0), ([X1], 0), ([X2], 0), (ATOL_, 0), (QUAD_, 0), (IERR_, 0))
    if numxer((NERR_, 0)) != 2:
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
        _io.write(LUN, "/' **********B-SPLINE PACKAGE PASSED ALL TESTS**********'", [])
    if IPASS_[oIPASS] == 0 and KPRINT >= 1:
        _io.write(LUN, "/' *********B-SPLINE PACKAGE FAILED SOME TESTS**********'", [])
    return
