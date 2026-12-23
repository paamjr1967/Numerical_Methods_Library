from .._rt import _common, _io, _pad
from ..routines.dbvsup import dbvsup
from .pass_ import pass_

C_DSAVEX = _common('DSAVEX', 2)
XPTS = [60.0, 55.0, 50.0, 45.0, 40.0, 38.0, 36.0, 34.0, 32.0, 31.0, 30.8, 30.6, 30.4, 30.2, 30.0]
YANS = [5.0, -0.6888880126, 8.609248635, -1.083092311, 16.74923836, -2.072210073, 33.51098494, -4.47926378, 
    66.01103894, -8.909222513, 85.79580988, -10.98742758, 110.6536877, -14.02469444, 142.122822, 
    -17.42236546, 180.3383474, -20.86465851, 201.7054332, -19.90879843, 205.1622475, -13.24886978, 
    205.9197452, 10.51529813, 197.2191446, 93.20592785, 155.6894846, 380.1682434, 1.818989404e-12, 
    1379.853993]

def qxdbvs(_LUN, _KPRINT, _IPASS):
    """Quick check for DBVSUP."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    NFC_ = [0]
    IFLAG_ = [0]
    AE = RE = SVE = TOL = RELER = ABSER = 0.0
    MSG = '    '
    I = NROWY = NCOMP = NXPTS = NROWA = NIC = NROWB = IGOFX = NDW = NDIW = NEQIVP = NUMORT = 0
    J = L = KONT = KOUNT = IPSS = 0
    ITMP = [0]*309
    IWORK = [0]*400
    WORK = [0.0]*1300
    Y = [0.0]*360
    A = [0.0]*308
    ALPHA = [0.0]*302
    B = [0.0]*308
    BETA = [0.0]*302
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if KPRINT >= 2:
                _io.write(LUN, "'1'", [])
                _io.write(LUN, "/' DBVSUP QUICK CHECK'", [])
            for I in range(1, 10):
                ITMP[I-1] = 0
            TOL = 0.001
            C_DSAVEX[0] = 0.0
            NROWY = 4
            NCOMP = 2
            NXPTS = 15
            A[0] = 1.0
            A[2] = 0.0
            NROWA = 2
            ALPHA[0] = 5.0
            NIC = 1
            B[0] = 1.0
            B[2] = 0.0
            NROWB = 2
            BETA[0] = 0.0
            NFC_[0] = 1
            IGOFX = 1
            RE = 1e-05
            AE = 1e-05
            NDW = 1000
            NDIW = 100
            NEQIVP = 0
            IPASS_[oIPASS] = 1
            for I in range(1, 16):
                IWORK[I-1] = 0
            dbvsup((Y, 0), ([NROWY], 0), ([NCOMP], 0), (XPTS, 0), ([NXPTS], 0), (A, 0), ([NROWA], 0), (ALPHA, 0), ([NIC], 0), (B, 0), ([NROWB], 0), (BETA, 0), (NFC_, 0), ([IGOFX], 0), ([RE], 0), ([AE], 0), (IFLAG_, 0), (WORK, 0), ([NDW], 0), (IWORK, 0), ([NDIW], 0), ([NEQIVP], 0))
            if IFLAG_[0] != 0:
                IPASS_[oIPASS] = 0
                if KPRINT > 1:
                    _io.write(LUN, "10X,'IFLAG =',I2", [IFLAG_[0]])
            else:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        NUMORT = IWORK[0]
                        for J in range(1, NXPTS + 1):
                            for L in range(1, 3):
                                ABSER = abs(YANS[L+J*2-3] - Y[L+J*4-5])
                                RELER = ABSER/abs(YANS[L+J*2-3])
                                if RELER > TOL and ABSER > TOL:
                                    IPASS_[oIPASS] = 0
                        if KPRINT == 0 or KPRINT == 1 and IPASS_[oIPASS] == 1:
                            _p1 = 190
                            _j = 190
                            break
                        if KPRINT != 1 or IPASS_[oIPASS] != 0:
                            if KPRINT >= 3 or IPASS_[oIPASS] == 0:
                                _io.write(LUN, "/' ACCURACY TEST'", [])
                                _io.write(LUN, "/' NUMBER OF ORTHONORMALIZATIONS =',I3", [NUMORT])
                                _io.write(LUN, "/' ORTHONORMALIZATION POINTS ARE'/(1X,4F10.2)", [*[_x for J_i in range(1, NUMORT + 1) for _x in [WORK[J_i-1]]]])
                                _io.write(LUN, "//20X,'CALCULATION',30X,'TRUE SOLUTION'/                     2X,'X',14X,'Y',17X,'Y-PRIME',15X,'Y',17X,'Y-PRIME'/", [])
                                for J in range(1, NXPTS + 1):
                                    MSG = _pad('PASS', 4)
                                    ABSER = abs(YANS[J*2-2] - Y[J*4-4])
                                    RELER = ABSER/abs(YANS[J*2-2])
                                    if RELER > TOL and ABSER > TOL:
                                        MSG = _pad('FAIL', 4)
                                    ABSER = abs(YANS[J*2-1] - Y[J*4-3])
                                    RELER = ABSER/abs(YANS[J*2-1])
                                    if RELER > TOL and ABSER > TOL:
                                        MSG = _pad('FAIL', 4)
                                    _io.write(LUN, 'F5.1,4E20.7,5X,A', [XPTS[J-1], Y[J*4-4], Y[J*4-3], YANS[J*2-2], YANS[J*2-1], MSG])
                        pass_(_LUN, ([1], 0), _IPASS)
                        if KPRINT == 1:
                            _p1 = 190
                            _j = 190
                            break
                        KONT = 1
                        _io.write(LUN, "/' (7) TESTS OF IFLAG VALUES'", [])
                        KOUNT = 1
                        NROWY = 1
                        while True:
                            _p3 = 0
                            while True:
                                if _p3 == 0:
                                    for I in range(1, 16):
                                        IWORK[I-1] = 0
                                    dbvsup((Y, 0), ([NROWY], 0), ([NCOMP], 0), (XPTS, 0), ([NXPTS], 0), (A, 0), ([NROWA], 0), (ALPHA, 0), ([NIC], 0), (B, 0), ([NROWB], 0), (BETA, 0), (NFC_, 0), ([IGOFX], 0), ([RE], 0), ([AE], 0), (IFLAG_, 0), (WORK, 0), ([NDW], 0), (IWORK, 0), ([NDIW], 0), ([NEQIVP], 0))
                                    _t4 = KOUNT
                                    if _t4 == 1:
                                        _p3 = 80
                                        continue
                                    if _t4 == 2:
                                        _p3 = 90
                                        continue
                                    if _t4 == 3:
                                        _p3 = 100
                                        continue
                                    if _t4 == 4:
                                        _p3 = 110
                                        continue
                                    if _t4 == 5:
                                        _p3 = 120
                                        continue
                                    if _t4 == 6:
                                        _p3 = 130
                                        continue
                                    if _t4 == 7:
                                        _p2 = 140
                                        _j = 140
                                        break
                                    _p3 = 80
                                if _p3 == 80:
                                    _io.write(LUN, "/' IFLAG SHOULD BE -2, IFLAG =',I3", [IFLAG_[0]])
                                    if IFLAG_[0] == -2:
                                        ITMP[KONT-1] = 1
                                    KONT = KONT + 1
                                    KOUNT = 2
                                    NROWY = 2
                                    IGOFX = 3
                                    _j = 150
                                    break
                                if _p3 == 90:
                                    _io.write(LUN, "/' IFLAG SHOULD BE -2, IFLAG =',I3", [IFLAG_[0]])
                                    if IFLAG_[0] == -2:
                                        ITMP[KONT-1] = 1
                                    KONT = KONT + 1
                                    KOUNT = 3
                                    IGOFX = 1
                                    RE = -1.0
                                    AE = -2.0
                                    _j = 150
                                    break
                                if _p3 == 100:
                                    _io.write(LUN, "/' IFLAG SHOULD BE -2, IFLAG =',I3", [IFLAG_[0]])
                                    if IFLAG_[0] == -2:
                                        ITMP[KONT-1] = 1
                                    KONT = KONT + 1
                                    KOUNT = 4
                                    RE = 1e-05
                                    AE = 1e-05
                                    NROWA = 0
                                    _p3 = 110
                                if _p3 == 110:
                                    _io.write(LUN, "/' IFLAG SHOULD BE -2, IFLAG =',I3", [IFLAG_[0]])
                                    if IFLAG_[0] == -2:
                                        ITMP[KONT-1] = 1
                                    KONT = KONT + 1
                                    KOUNT = 5
                                    NROWA = 2
                                    NROWB = 0
                                    _p3 = 120
                                if _p3 == 120:
                                    _io.write(LUN, "/' IFLAG SHOULD BE -2, IFLAG =',I3", [IFLAG_[0]])
                                    if IFLAG_[0] == -2:
                                        ITMP[KONT-1] = 1
                                    KONT = KONT + 1
                                    KOUNT = 6
                                    NROWB = 2
                                    NDIW = 17
                                    _j = 150
                                    break
                                if _p3 == 130:
                                    _io.write(LUN, "/' IFLAG SHOULD BE -1, IFLAG =',I3", [IFLAG_[0]])
                                    if IFLAG_[0] == -1:
                                        ITMP[KONT-1] = 1
                                    KONT = KONT + 1
                                    KOUNT = 7
                                    NDIW = 100
                                    SVE = XPTS[0]
                                    XPTS[0] = XPTS[3]
                                    XPTS[3] = SVE
                                    _j = 150
                                    break
                                break
                            if _j in (150,):
                                _j = 0; continue
                            if _j: break
                            break
                        if _j:
                            _j = 0; continue
                        _p2 = 140
                    if _p2 == 140:
                        _io.write(LUN, "/' IFLAG SHOULD BE -2, IFLAG =',I3", [IFLAG_[0]])
                        if IFLAG_[0] == -2:
                            ITMP[KONT-1] = 1
                    break
                if _j:
                    _j = 0; continue
            IPSS = 1
            for I in range(1, KONT + 1):
                IPSS = IPSS*ITMP[I-1]
            pass_(_LUN, ([2], 0), ([IPSS], 0))
            IPASS_[oIPASS] = IPASS_[oIPASS]*IPSS
            _p1 = 190
        if _p1 == 190:
            if IPASS_[oIPASS] == 1 and KPRINT > 1:
                _io.write(LUN, "/' ***************DBVSUP PASSED ALL TESTS***************'", [])
            if IPASS_[oIPASS] == 0 and KPRINT != 0:
                _io.write(LUN, "/' ***************DBVSUP FAILED SOME TESTS**************'", [])
            return
        break
