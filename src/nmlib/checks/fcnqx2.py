from .._rt import _io, _pow, _setsub, atan, log10
from ..routines.dxcon import dxcon
from .dxcsrt import dxcsrt
from ..routines.dxlegf import dxlegf
from ..routines.dxnrmp import dxnrmp
from ..routines.dxset import dxset
from ..routines.i1mach import i1mach
from ..routines.numxer import numxer
from ..routines.xerclr import xerclr
from ..routines.xsetf import xsetf

def fcnqx2(_LUN, _KPRINT, _IPASS):
    """THIS IS A QUICK CHECK PROGRAM FOR THE SUBROUTINES DXLEGF AND DXNRMP WHICH CALCULATE LEGENDRE FUNCTIONS"""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IERROR_ = [0]
    MU1_ = [0]
    MU2_ = [0]
    ISIG_ = [0]
    NERR_ = [0]
    FMT = FMTF = FMTI = '                                  '
    DEG = THETA = DNU1 = DZERO = X11 = X12 = X13 = X21 = X22 = X23 = NU = 0.0
    IRAD = NRADPL = NBITS = IERR = NUDIFF = ISUM = NDEC = I = IX11 = IX12 = IX13 = IX21 = 0
    IX22 = IX23 = MU = NU1 = ID = N = 0
    P = [0.0]*310
    Q = [0.0]*310
    R = [0.0]*310
    C1 = [0.0]*310
    C2 = [0.0]*310
    IP = [0]*310
    IQ = [0]*310
    IR = [0]*310
    IC1 = [0]*310
    IC2 = [0]*310
    PN = [0.0]*310
    IPN = [0]*310
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if KPRINT >= 2:
                _io.write(LUN, "' ** TEST DOUBLE PRECISION LEGENDRE FUNCTION ROUTINES',    ' IN FCNPAK ** ',/", [])
            IPASS_[oIPASS] = 1
            IRAD = 0
            NRADPL = 0
            DZERO = 0.0
            NBITS = 0
            dxset(([IRAD], 0), ([NRADPL], 0), ([DZERO], 0), ([NBITS], 0), (IERROR_, 0))
            if IERROR_[0] != 0:
                IPASS_[oIPASS] = 0
            IERR = 0
            DNU1 = 2000.4
            if i1mach(([16], 0))*log10(float(i1mach(([10], 0)))) < 150.0:
                DNU1 = 100.4
            if not KPRINT <= 2:
                if i1mach(([16], 0)) < 500:
                    _io.write(LUN, "' ON COMPUTERS WITH MAXIMUM EXPONENT LESS THAN 500, SMALL'/' TEST VALUES FOR NU, MU ARE USED. IF LARGER THAN OR EQUAL 500,'/ ' LARGER VALUES ARE USED. THIS COMPUTER USES THE SMALLER VALUES.'", [])
                if i1mach(([16], 0)) >= 500:
                    _io.write(LUN, "' ON COMPUTERS WITH MAXIMUM EXPONENT LESS THAN 500, SMALL'/' TEST VALUES FOR NU, MU ARE USED. IF LARGER THAN OR EQUAL 500,'/ ' LARGER VALUES ARE USED. THIS COMPUTER USES THE LARGER VALUES.'", [])
            NUDIFF = 5
            MU1_[0] = int(DNU1)
            MU2_[0] = MU1_[0]
            DEG = 0.1
            THETA = DEG*4.0*atan(1.0)/180.0
            ISUM = 0
            NDEC = int((i1mach(([14], 0)) - 1)*log10(float(i1mach(([10], 0)))))
            FMT = _setsub(FMT, 1, 20, '(1X, 6X, 4H   (,E50.')
            FMT = _setsub(FMT, 21, 22, _io.sformat('(I2)', [NDEC]))
            FMT = _setsub(FMT, 23, 34, ',1H,,I8,1H))')
            FMTF = _setsub(FMTF, 1, 20, '(1X,F6.1,4H   (,E50.')
            FMTF = _setsub(FMTF, 21, 22, _io.sformat('(I2)', [NDEC]))
            FMTF = _setsub(FMTF, 23, 34, ',1H,,I8,1H))')
            FMTI = _setsub(FMTI, 1, 20, '(1X, I6, 4H   (,E50.')
            FMTI = _setsub(FMTI, 21, 22, _io.sformat('(I2)', [NDEC]))
            FMTI = _setsub(FMTI, 23, 34, ',1H,,I8,1H))')
            if KPRINT > 2:
                _io.write(LUN, "/                                                          ' TEST 1, FIXED MU = ',I4,' AND THETA = ',F3.1,                   ' DEGREES, RECURRENCE IN NU,'/                                    '         CASORATIS SHOULD = 1.0'", [MU1_[0], DEG])
            dxlegf(([DNU1], 0), ([NUDIFF], 0), (MU1_, 0), (MU2_, 0), ([THETA], 0), ([1], 0), (P, 0), (IP, 0), (IERROR_, 0))
            ISUM = ISUM + IERROR_[0]
            dxlegf(([DNU1], 0), ([NUDIFF], 0), (MU1_, 0), (MU2_, 0), ([THETA], 0), ([2], 0), (Q, 0), (IQ, 0), (IERROR_, 0))
            ISUM = ISUM + IERROR_[0]
            dxlegf(([DNU1], 0), ([NUDIFF], 0), (MU1_, 0), (MU2_, 0), ([THETA], 0), ([3], 0), (R, 0), (IR, 0), (IERROR_, 0))
            ISUM = ISUM + IERROR_[0]
            dxcsrt(([DNU1], 0), ([NUDIFF], 0), (MU1_, 0), (MU2_, 0), ([THETA], 0), (P, 0), (Q, 0), (R, 0), (IP, 0), (IQ, 0), (IR, 0), (C1, 0), (IC1, 0), (C2, 0), (IC2, 0), (IERROR_, 0))
            ISUM = ISUM + IERROR_[0]
            for I in range(1, 7):
                dxcon((P, I-1), (IP, I-1), (IERROR_, 0))
                ISUM = ISUM + IERROR_[0]
                dxcon((Q, I-1), (IQ, I-1), (IERROR_, 0))
                ISUM = ISUM + IERROR_[0]
                dxcon((R, I-1), (IR, I-1), (IERROR_, 0))
                ISUM = ISUM + IERROR_[0]
            X11 = P[0]
            IX11 = IP[0]
            X12 = R[0]
            IX12 = IR[0]
            X13 = Q[0]
            IX13 = IQ[0]
            if KPRINT > 2:
                _io.write(LUN, '(A)', ['     NU   CASORATI 1'])
                NU = DNU1
                for I in range(1, 6):
                    _io.write(LUN, FMTF, [NU, C1[I-1], IC1[I-1]])
                    NU = NU + 1.0
                _io.write(LUN, '(A)', ['     NU   CASORATI 2'])
                NU = DNU1
                for I in range(1, 6):
                    _io.write(LUN, FMTF, [NU, C2[I-1], IC2[I-1]])
                    NU = NU + 1.0
            for I in range(1, 6):
                if abs(1.0 - C1[I-1]) >= _pow(10.0, 6 - NDEC):
                    _p1 = 40
                    _j = 40
                    break
                if abs(1.0 - C2[I-1]) >= _pow(10.0, 6 - NDEC):
                    _p1 = 40
                    _j = 40
                    break
            if _j:
                _j = 0; continue
            if ISUM == 0:
                if KPRINT >= 2:
                    _io.write(LUN, "' ***** TEST 1 (DOUBLE PRECISION) PASSED *****'", [])
                _p1 = 50
                continue
            _p1 = 40
        if _p1 == 40:
            if KPRINT >= 1:
                _io.write(LUN, "' ***** TEST 1 (DOUBLE PRECISION) FAILED *****'", [])
            IERR = IERR + 1
            IPASS_[oIPASS] = 0
            _p1 = 50
        if _p1 == 50:
            NUDIFF = 0
            MU1_[0] = MU2_[0] - 5
            ISUM = 0
            if KPRINT > 2:
                _io.write(LUN, "/                                                          ' TEST 2, FIXED NU = ',F6.1,' AND THETA = ',F3.1,                 ' DEGREES, RECURRENCE IN MU,'/                                    '         CASORATIS SHOULD = 1.0'", [DNU1, DEG])
            dxlegf(([DNU1], 0), ([NUDIFF], 0), (MU1_, 0), (MU2_, 0), ([THETA], 0), ([1], 0), (P, 0), (IP, 0), (IERROR_, 0))
            ISUM = ISUM + IERROR_[0]
            dxlegf(([DNU1], 0), ([NUDIFF], 0), (MU1_, 0), (MU2_, 0), ([THETA], 0), ([2], 0), (Q, 0), (IQ, 0), (IERROR_, 0))
            ISUM = ISUM + IERROR_[0]
            dxlegf(([DNU1], 0), ([NUDIFF], 0), (MU1_, 0), (MU2_, 0), ([THETA], 0), ([3], 0), (R, 0), (IR, 0), (IERROR_, 0))
            ISUM = ISUM + IERROR_[0]
            dxcsrt(([DNU1], 0), ([NUDIFF], 0), (MU1_, 0), (MU2_, 0), ([THETA], 0), (P, 0), (Q, 0), (R, 0), (IP, 0), (IQ, 0), (IR, 0), (C1, 0), (IC1, 0), (C2, 0), (IC2, 0), (IERROR_, 0))
            ISUM = ISUM + IERROR_[0]
            for I in range(1, 7):
                dxcon((P, I-1), (IP, I-1), (IERROR_, 0))
                ISUM = ISUM + IERROR_[0]
                dxcon((Q, I-1), (IQ, I-1), (IERROR_, 0))
                ISUM = ISUM + IERROR_[0]
                dxcon((R, I-1), (IR, I-1), (IERROR_, 0))
                ISUM = ISUM + IERROR_[0]
            X21 = P[5]
            IX21 = IP[5]
            X22 = R[5]
            IX22 = IR[5]
            X23 = Q[5]
            IX23 = IQ[5]
            if KPRINT > 2:
                _io.write(LUN, '(A)', ['     MU   CASORATI 3'])
                MU = MU1_[0]
                for I in range(1, 6):
                    _io.write(LUN, FMTI, [MU, C1[I-1], IC1[I-1]])
                    MU = MU + 1
                _io.write(LUN, '(A)', ['     MU   CASORATI 4'])
                MU = MU1_[0]
                for I in range(1, 6):
                    _io.write(LUN, FMTI, [MU, C2[I-1], IC2[I-1]])
                    MU = MU + 1
            for I in range(1, 6):
                if abs(1.0 - C1[I-1]) >= _pow(10.0, 6 - NDEC):
                    _p1 = 80
                    _j = 80
                    break
                if abs(1.0 - C2[I-1]) >= _pow(10.0, 6 - NDEC):
                    _p1 = 80
                    _j = 80
                    break
                if ISUM != 0:
                    _p1 = 80
                    _j = 80
                    break
            if _j:
                _j = 0; continue
            if KPRINT >= 2:
                _io.write(LUN, "' ***** TEST 2 (DOUBLE PRECISION) PASSED *****'", [])
            _p1 = 85
            continue
        if _p1 == 80:
            if KPRINT >= 1:
                _io.write(LUN, "' ***** TEST 2 (DOUBLE PRECISION) FAILED *****'", [])
            IERR = IERR + 1
            IPASS_[oIPASS] = 0
            _p1 = 85
        if _p1 == 85:
            if KPRINT > 2:
                _io.write(LUN, "/                                                          ' TEST 3, COMPARISON OF VALUES FROM TEST 1 AND TEST 2',           ' WITH THETA = ',F3.1,' DEGREES,'/                                '         MU = ',I4,' AND NU = ',F6.1", [DEG, MU2_[0], DNU1])
                _io.write(LUN, '(A)', ['          P(-MU,NU)'])
                _io.write(LUN, FMT, [X11, IX11])
                _io.write(LUN, FMT, [X21, IX21])
                _io.write(LUN, '(A)', ['          P(MU,NU)'])
                _io.write(LUN, FMT, [X12, IX12])
                _io.write(LUN, FMT, [X22, IX22])
                _io.write(LUN, '(A)', ['          Q(MU,NU)'])
                _io.write(LUN, FMT, [X13, IX13])
                _io.write(LUN, FMT, [X23, IX23])
            if not abs((X11 - X21)/X11) >= _pow(10.0, 6 - NDEC):
                if abs((X12 - X22)/X12) >= _pow(10.0, 6 - NDEC):
                    _p1 = 90
                    continue
                if abs((X13 - X23)/X13) >= _pow(10.0, 6 - NDEC):
                    _p1 = 90
                    continue
                if IX11 != IX21:
                    _p1 = 90
                    continue
                if IX12 != IX22:
                    _p1 = 90
                    continue
                if IX13 != IX23:
                    _p1 = 90
                    continue
                if KPRINT >= 2:
                    _io.write(LUN, "' ***** TEST 3 (DOUBLE PRECISION) PASSED *****'", [])
                _p1 = 100
                continue
            _p1 = 90
        if _p1 == 90:
            if KPRINT >= 1:
                _io.write(LUN, "' ***** TEST 3 (DOUBLE PRECISION) FAILED *****'", [])
            IERR = IERR + 1
            IPASS_[oIPASS] = 0
            _p1 = 100
        if _p1 == 100:
            ISUM = 0
            DNU1 = 100.0
            NUDIFF = 0
            MU1_[0] = 10
            MU2_[0] = 10
            if KPRINT > 2:
                _io.write(LUN, "/                                                          ' TEST 4, COMPARISON OF VALUES FROM DXLEGF AND DXNRMP',           ' WITH THETA = ',F3.1,' DEGREES,'/                                '         MU = ',I4,' AND NU = ',F6.1", [DEG, MU1_[0], DNU1])
            dxlegf(([DNU1], 0), ([NUDIFF], 0), (MU1_, 0), (MU2_, 0), ([THETA], 0), ([4], 0), (PN, 0), (IPN, 0), (IERROR_, 0))
            ISUM = ISUM + IERROR_[0]
            X11 = PN[0]
            IX11 = IPN[0]
            NU1 = 100
            dxnrmp(([NU1], 0), (MU1_, 0), (MU2_, 0), ([THETA], 0), ([2], 0), (PN, 0), (IPN, 0), (ISIG_, 0), (IERROR_, 0))
            ISUM = ISUM + IERROR_[0]
            X21 = PN[0]
            IX21 = IPN[0]
            if KPRINT > 2:
                _io.write(LUN, '(A)', ['          NORMALIZED P'])
                _io.write(LUN, FMT, [X11, IX11])
                _io.write(LUN, FMT, [X21, IX21])
            if not abs((X11 - X21)/X11) >= _pow(10.0, 6 - NDEC):
                if IX11 != IX21:
                    _p1 = 110
                    continue
                if ISUM != 0:
                    _p1 = 110
                    continue
                if KPRINT >= 2:
                    _io.write(LUN, "' ***** TEST 4 (DOUBLE PRECISION) PASSED *****'", [])
                _p1 = 120
                continue
            _p1 = 110
        if _p1 == 110:
            if KPRINT >= 1:
                _io.write(LUN, "' ***** TEST 4 (DOUBLE PRECISION) FAILED *****'", [])
            IERR = IERR + 1
            IPASS_[oIPASS] = 0
            _p1 = 120
        if _p1 == 120:
            xsetf(([-1], 0))
            if KPRINT <= 2:
                xsetf(([0], 0))
            if KPRINT > 2:
                _io.write(LUN, "/' TEST 5, TEST OF ERROR HANDLING. 3 ERROR MESSAGES',      ' SHOULD BE PRINTED.'", [])
            NUDIFF = 0
            MU2_[0] = MU1_[0]
            ID = 5
            xerclr()
            dxlegf(([DNU1], 0), ([NUDIFF], 0), (MU1_, 0), (MU2_, 0), ([THETA], 0), ([ID], 0), (P, 0), (IP, 0), (IERROR_, 0))
            N = numxer((NERR_, 0))
            if N == IERROR_[0]:
                MU2_[0] = MU1_[0] + 5
                NUDIFF = 5
                xerclr()
                dxlegf(([DNU1], 0), ([NUDIFF], 0), (MU1_, 0), (MU2_, 0), ([THETA], 0), ([1], 0), (P, 0), (IP, 0), (IERROR_, 0))
                N = numxer((NERR_, 0))
                if N != IERROR_[0]:
                    _p1 = 125
                    continue
                NUDIFF = 0
                THETA = 2.0
                xerclr()
                dxlegf(([DNU1], 0), ([NUDIFF], 0), (MU1_, 0), (MU2_, 0), ([THETA], 0), ([1], 0), (P, 0), (IP, 0), (IERROR_, 0))
                N = numxer((NERR_, 0))
                if N != IERROR_[0]:
                    _p1 = 125
                    continue
                if KPRINT >= 2:
                    _io.write(LUN, "' ***** TEST 5 (DOUBLE PRECISION) PASSED *****'", [])
                _p1 = 135
                continue
            _p1 = 125
        if _p1 == 125:
            if KPRINT >= 1:
                _io.write(LUN, "' ***** TEST 5 (DOUBLE PRECISION) FAILED *****'", [])
            IERR = IERR + 1
            IPASS_[oIPASS] = 0
            _p1 = 135
        if _p1 == 135:
            if IERR == 0:
                return
            if KPRINT >= 2:
                _io.write(LUN, "/'  TESTS COMPLETED, NUMBER OF TESTS FAILED = ',I2", [IERR])
            return
        break
