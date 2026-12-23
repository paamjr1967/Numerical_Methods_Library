from .._rt import _io
from ..routines.dcopy import dcopy
from ..routines.dsplp import dsplp
from ..routines.dusrmt import dusrmt
from .pass_ import pass_

def dplpqx(_LUN, _KPRINT, _IPASS):
    """Quick check for DSPLP."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    INFO_ = [0]
    ICNT = MRELAS = NVARS = LW = LIW = KOUNT = MM = KK = IC = IV = IVV = I = 0
    J = 0
    ZERO = 0.0
    IND = [0]*360
    IBASIS = [0]*360
    IWORK = [0]*1200
    ISOLN = [0]*314
    COSTS = [0.0]*337
    PRGOPT = [0.0]*350
    DATTRV = [0.0]*510
    BL = [0.0]*360
    BU = [0.0]*360
    PRIMAL = [0.0]*360
    DUALS = [0.0]*360
    WORK = [0.0]*1100
    D = [0.0]*818
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if KPRINT >= 2:
                _io.write(LUN, "'1 DSPLP QUICK CHECK'", [])
            ICNT = 1
            ZERO = 0.0
            IPASS_[oIPASS] = 0
            LIW = 900
            LW = 800
            MRELAS = 14
            NVARS = 37
            COSTS[0] = 1.03
            COSTS[1] = 0.985
            COSTS[2] = 0.997
            COSTS[3] = 1.036
            COSTS[4] = 1.005
            COSTS[5] = 0.98
            COSTS[6] = 1.004
            COSTS[7] = 0.993
            COSTS[8] = 1.018
            COSTS[9] = 0.947
            COSTS[10] = 0.91
            COSTS[11] = 1.028
            COSTS[12] = 0.957
            COSTS[13] = 1.025
            COSTS[14] = 1.036
            COSTS[15] = 1.06
            COSTS[16] = 0.954
            COSTS[17] = 0.891
            COSTS[18] = 0.921
            COSTS[19] = 1.04
            COSTS[20] = 0.912
            COSTS[21] = 0.926
            COSTS[22] = 1.0
            COSTS[23] = 0.0
            COSTS[24] = 0.0
            COSTS[25] = 0.0
            COSTS[26] = 0.0
            COSTS[27] = 0.0
            COSTS[28] = 0.0
            COSTS[29] = 0.0
            COSTS[30] = 0.0
            COSTS[31] = 0.0
            COSTS[32] = 0.0
            COSTS[33] = 0.0
            COSTS[34] = 0.0
            COSTS[35] = 0.0
            COSTS[36] = 0.0
            dcopy(([14*37], 0), ([ZERO], 0), ([0], 0), (D, 0), ([1], 0))
            D[0] = 1.04
            D[308] = 1.0
            D[322] = -1.0
            D[71] = 0.04125
            D[85] = 0.0525
            D[225] = 0.04875
            D[323] = 1.0
            D[337] = -1.0
            D[100] = 0.05625
            D[114] = 0.06875
            D[142] = 0.0225
            D[338] = 1.0
            D[352] = -1.0
            D[17] = 1.04
            D[31] = 1.05375
            D[59] = 1.06125
            D[157] = 0.08
            D[213] = 0.09375
            D[241] = 0.0375
            D[255] = 0.04625
            D[269] = 0.08125
            D[297] = 0.0525
            D[353] = 1.0
            D[367] = -1.0
            D[130] = 0.04375
            D[368] = 1.0
            D[382] = -1.0
            D[47] = 1.05875
            D[173] = 0.045
            D[187] = 0.06375
            D[201] = 0.06625
            D[285] = 0.05
            D[383] = 1.0
            D[397] = -1.0
            D[76] = 1.04125
            D[90] = 1.0525
            D[104] = 1.05625
            D[118] = 1.06875
            D[146] = 0.0225
            D[230] = 0.04875
            D[398] = 1.0
            D[412] = -1.0
            D[133] = 1.04375
            D[161] = 0.08
            D[175] = 0.045
            D[189] = 0.06375
            D[203] = 0.06625
            D[217] = 0.09375
            D[245] = 0.0375
            D[259] = 0.04625
            D[273] = 0.08125
            D[287] = 0.05
            D[301] = 0.0525
            D[413] = 1.0
            D[427] = -1.0
            D[148] = 1.0225
            D[232] = 0.04875
            D[428] = 1.0
            D[442] = -1.0
            D[163] = 1.08
            D[177] = 1.045
            D[191] = 1.06375
            D[205] = 1.06625
            D[219] = 1.09375
            D[247] = 0.0375
            D[261] = 0.04625
            D[275] = 0.08125
            D[289] = 0.05
            D[303] = 0.0525
            D[443] = 1.0
            D[457] = -1.0
            D[234] = 1.04875
            D[458] = 1.0
            D[472] = -1.0
            D[249] = 1.0375
            D[263] = 1.04625
            D[277] = 1.08125
            D[291] = 1.05
            D[305] = 0.0525
            D[473] = 1.0
            D[487] = -1.0
            D[488] = 1.0
            D[502] = -1.0
            D[307] = 1.0525
            D[503] = 1.0
            D[517] = -1.0
            KOUNT = 1
            for MM in range(1, NVARS + 1):
                DATTRV[KOUNT-1] = float(-MM)
                for KK in range(1, MRELAS + 1):
                    if D[KK+MM*14-15] != ZERO:
                        KOUNT = KOUNT + 1
                        DATTRV[KOUNT-1] = float(KK)
                        KOUNT = KOUNT + 1
                        DATTRV[KOUNT-1] = D[KK+MM*14-15]
                KOUNT = KOUNT + 1
            DATTRV[KOUNT-1] = ZERO
            for IC in range(1, NVARS + 1):
                BL[IC-1] = ZERO
                IND[IC-1] = 3
                BU[IC-1] = 10000000.0
            for IV in range(1, MRELAS + 1):
                IVV = IV + NVARS
                IND[IVV-1] = 3
                BL[IVV-1] = 100.0
                BU[IVV-1] = 100000000.0
            PRGOPT[0] = 18.0
            PRGOPT[1] = 59.0
            PRGOPT[2] = 0.0
            PRGOPT[3] = 1.0
            PRGOPT[4] = 3.0
            PRGOPT[5] = 8.0
            PRGOPT[6] = 10.0
            PRGOPT[7] = 11.0
            PRGOPT[8] = 16.0
            PRGOPT[9] = 17.0
            PRGOPT[10] = 21.0
            PRGOPT[11] = 22.0
            PRGOPT[12] = 24.0
            PRGOPT[13] = 25.0
            PRGOPT[14] = 27.0
            PRGOPT[15] = 28.0
            PRGOPT[16] = 35.0
            PRGOPT[17] = 21.0
            PRGOPT[18] = 51.0
            PRGOPT[19] = 0.0
            PRGOPT[20] = 1.0
            dsplp(dusrmt, ([MRELAS], 0), ([NVARS], 0), (COSTS, 0), (PRGOPT, 0), (DATTRV, 0), (BL, 0), (BU, 0), (IND, 0), (INFO_, 0), (PRIMAL, 0), (DUALS, 0), (IBASIS, 0), (WORK, 0), ([LW], 0), (IWORK, 0), ([LIW], 0))
            for I in range(1, MRELAS + 1):
                ISOLN[I-1] = int(PRGOPT[I+2])
            IPASS_[oIPASS] = 1
            for J in range(1, MRELAS + 1):
                for I in range(1, MRELAS + 1):
                    if ISOLN[I-1] == IBASIS[J-1]:
                        _j = 70
                        break
                if _j:
                    _j = 0; continue
                IPASS_[oIPASS] = 0
                _p1 = 80
                _j = 80
                break
            if _j:
                _j = 0; continue
            _p1 = 80
        if _p1 == 80:
            if KPRINT >= 2:
                _io.write(LUN, "/'     ISOLN    IBASIS'/(2I10)", [*[_x for I_i in range(1, MRELAS + 1) for _x in [ISOLN[I_i-1], IBASIS[I_i-1]]]])
            if KPRINT >= 2 or KPRINT == 1 and IPASS_[oIPASS] != 1:
                pass_(_LUN, ([ICNT], 0), _IPASS)
            if KPRINT >= 1 and IPASS_[oIPASS] != 1:
                _io.write(LUN, "/' ************ DSPLP FAILED SOME TESTS ***************'", [])
            if KPRINT >= 2 and IPASS_[oIPASS] == 1:
                _io.write(LUN, "/' ************ DSPLP PASSED ALL TESTS ****************'", [])
            return
        break
