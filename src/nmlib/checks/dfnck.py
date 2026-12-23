from .._rt import _io, log, sqrt
from ..routines.d1mach import d1mach
from ..routines.d9atn1 import d9atn1
from ..routines.d9ln2r import d9ln2r
from ..routines.dacosh import dacosh
from ..routines.dai import dai
from ..routines.daie import daie
from ..routines.dasinh import dasinh
from ..routines.datanh import datanh
from ..routines.dbesi0 import dbesi0
from ..routines.dbesi1 import dbesi1
from ..routines.dbesj0 import dbesj0
from ..routines.dbesj1 import dbesj1
from ..routines.dbesk0 import dbesk0
from ..routines.dbesk1 import dbesk1
from ..routines.dbesks import dbesks
from ..routines.dbesy0 import dbesy0
from ..routines.dbesy1 import dbesy1
from ..routines.dbeta import dbeta
from ..routines.dbetai import dbetai
from ..routines.dbi import dbi
from ..routines.dbie import dbie
from ..routines.dbinom import dbinom
from ..routines.dbsi0e import dbsi0e
from ..routines.dbsi1e import dbsi1e
from ..routines.dbsk0e import dbsk0e
from ..routines.dbsk1e import dbsk1e
from ..routines.dbskes import dbskes
from ..routines.dcbrt import dcbrt
from ..routines.dchu import dchu
from ..routines.dcosdg import dcosdg
from ..routines.dcot import dcot
from ..routines.ddaws import ddaws
from ..routines.de1 import de1
from ..routines.dei import dei
from ..routines.derf import derf
from ..routines.dexprl import dexprl
from ..routines.dfac import dfac
from ..routines.dgami import dgami
from ..routines.dgamic import dgamic
from ..routines.dgamit import dgamit
from ..routines.dgamma import dgamma
from ..routines.dgamr import dgamr
from ..routines.dli import dli
from ..routines.dlnrel import dlnrel
from ..routines.dpoch import dpoch
from ..routines.dpoch1 import dpoch1
from ..routines.dpsi import dpsi
from ..routines.dsindg import dsindg
from ..routines.dspenc import dspenc

V = [834451800.0, 2250829575120.0, 1307674368000.0, 8.222838654177922e+33, -2.0, 99.834079, 
    0.8660254037844386, -0.7071067811865476, 0.6420926159343308, -1.830487721712452, -0.2908191279935511, 
    -0.11160641027573869, 0.5, 0.7071067811865476, 0.13714983814723364, -1.0000005000003334e-06, 
    1.001251042318034, 0.9950166250831947, 0.24372086486531505, 0.19314718055994531, 0.11111222223333345, 
    3.14159265359, 0.099834079, -1.194763217, -0.11111222223333345, 2.646652412, -0.37867104306108795, 
    1.045163780117493, 0.5597735947761608, 0.10001958240663265, 0.4542199048631736, 1.8951178163559368, 
    0.5822405264650125, 1.6449340668482264, 0.886226925452758, -3.141592653589793, 0.3183098861837907, 
    8.823957200203801e-07, -0.28209479177387814, 1.875, 0.05135166683820503, 59.875, 1.5707963267948966, 
    0.000755006169037464, 0.42278433509846713, 2.3030010342976865, 0.9998566182637237, 0.8882907071839568, 
    0.1353352832366127, 0.00034693030629580145, 0.7869386805747332, 0.06316733917752582, 0.3812815664617709, 
    0.265625, 0.5204998778130465, 0.8883882317017078, 0.4244363835020223, 0.3370006597420934, 
    -0.1775967713143383, 0.22389077914123567, -0.32757913759146523, 0.5767248077568734, 0.5103756726497451, 
    -0.30851762524903376, 0.14786314339122683, -0.10703243154093754, 2.2795853023360673, 27.239871823604446, 
    1.590636854637329, 24.335642142450528, 0.11389387274953344, 0.0036910983340425942, 0.13986588181652243, 
    0.004044613445452165, 0.30850832255367105, 0.18354081260932836, 0.16397226694454237, 
    0.21526928924893765, 0.8415682150707714, 0.547807564313519, 0.6002738587883126, 1.0334768470686886, 
    0.886226925452758, 1.329340388179137, 2.8802375077214637, 0.5604991216397929, 0.6725989459677515, 
    0.9640584892204437, 0.46106850444789454, 0.9221370088957891, 0.23169360648083348, 0.01572592338047049, 
    0.29327715912994734, 0.21932220512871206, 0.8542770431031554, 1.878941503747895, 0.6748924111156303, 
    0.4647504801960925, 0.25, 0.7350086093003777, 0.406961787650673, 0.448256669291583, 0.5963473623231941, 
    0.7573420861221759, 0.7578721561413121]

def dfnck(_LUN, _KPRINT, _IPASS):
    """Quick check for the double precision Fullerton special functions."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    I = 0
    ERRMAX = ERRTOL = ABSERR = RELERR = 0.0
    Y = [0.0]*405
    Y[0] = dbinom(([35], 0), ([12], 0))
    Y[1] = dbinom(([50], 0), ([15], 0))
    Y[2] = dfac(([15], 0))
    Y[3] = dfac(([31], 0))
    Y[4] = dcbrt(([-8.0], 0))
    Y[5] = dcbrt(([995030.624365704], 0))
    Y[6] = dcosdg(([30.0], 0))
    Y[7] = dcosdg(([135.0], 0))
    Y[8] = dcot(([1.0], 0))
    Y[9] = dcot(([-0.5], 0))
    Y[10] = d9atn1(([0.5], 0))
    Y[11] = d9atn1(([2.0], 0))
    Y[12] = dsindg(([30.0], 0))
    Y[13] = dsindg(([135.0], 0))
    Y[14] = dlnrel(([0.147], 0))
    Y[15] = dlnrel(([-1e-06], 0))
    Y[16] = dexprl(([0.0025], 0))
    Y[17] = dexprl(([-0.01], 0))
    Y[18] = d9ln2r(([0.5], 0))
    Y[19] = d9ln2r(([1.0], 0))
    Y[20] = dacosh(([1.0061793164909483], 0))
    Y[21] = dacosh(([11.591953275523908], 0))
    Y[22] = dasinh(([0.10000000010129514], 0))
    Y[23] = dasinh(([-1.4999999994824063], 0))
    Y[24] = datanh(([-0.110657208041384], 0))
    Y[25] = datanh(([0.9899999999927913], 0))
    Y[26] = dli(([0.5], 0))
    Y[27] = dli(([2.0], 0))
    Y[28] = de1(([0.5], 0))
    Y[29] = de1(([1.5], 0))
    Y[30] = dei(([0.5], 0))
    Y[31] = dei(([1.0], 0))
    Y[32] = dspenc(([0.5], 0))
    Y[33] = dspenc(([1.0], 0))
    Y[34] = dgamma(([1.5], 0))
    Y[35] = dgamma(([-0.5], 0))*dgamma(([1.5], 0))
    Y[36] = dgamr(([-1.5], 0))*dgamr(([2.5], 0))
    Y[37] = dgamr(([10.5], 0))
    Y[38] = dpoch(([-0.5], 0), ([1.5], 0))
    Y[39] = dpoch(([0.5], 0), ([3.0], 0))
    Y[40] = dpoch1(([0.5], 0), ([2.5], 0))
    Y[41] = dpoch1(([10.5], 0), ([2.0], 0))
    Y[42] = dbeta(([0.5], 0), ([1.5], 0))
    Y[43] = dbeta(([5.5], 0), ([5.5], 0))
    Y[44] = dpsi(([2.0], 0))
    Y[45] = dpsi(([10.5], 0))
    Y[46] = dgami(([1.0], 0), ([8.85], 0))
    Y[47] = dgami(([2.0], 0), ([3.75], 0))
    Y[48] = dgamic(([1.0], 0), ([2.0], 0))
    Y[49] = dgamic(([2.0], 0), ([10.4], 0))
    Y[50] = dgamit(([1.0], 0), ([0.5], 0))
    Y[51] = dgamit(([2.0], 0), ([3.75], 0))
    Y[52] = dbetai(([0.5], 0), ([2.0], 0), ([1.5], 0))
    Y[53] = dbetai(([0.25], 0), ([1.5], 0), ([2.0], 0))
    Y[54] = derf(([0.5], 0))
    Y[55] = derf(([1.125], 0))
    Y[56] = ddaws(([0.5], 0))
    Y[57] = ddaws(([1.84], 0))
    Y[58] = dbesj0(([5.0], 0))
    Y[59] = dbesj0(([2.0], 0))
    Y[60] = dbesj1(([5.0], 0))
    Y[61] = dbesj1(([2.0], 0))
    Y[62] = dbesy0(([2.0], 0))
    Y[63] = dbesy0(([5.0], 0))
    Y[64] = dbesy1(([5.0], 0))
    Y[65] = dbesy1(([2.0], 0))
    Y[66] = dbesi0(([2.0], 0))
    Y[67] = dbesi0(([5.0], 0))
    Y[68] = dbesi1(([2.0], 0))
    Y[69] = dbesi1(([5.0], 0))
    Y[70] = dbesk0(([2.0], 0))
    Y[71] = dbesk0(([5.0], 0))
    Y[72] = dbesk1(([2.0], 0))
    Y[73] = dbesk1(([5.0], 0))
    Y[74] = dbsi0e(([2.0], 0))
    Y[75] = dbsi0e(([5.0], 0))
    Y[76] = dbsi1e(([5.0], 0))
    Y[77] = dbsi1e(([2.0], 0))
    Y[78] = dbsk0e(([2.0], 0))
    Y[79] = dbsk0e(([5.0], 0))
    Y[80] = dbsk1e(([5.0], 0))
    Y[81] = dbsk1e(([2.0], 0))
    dbskes(([0.5], 0), ([2.0], 0), ([3], 0), (Y, 82))
    dbskes(([0.5], 0), ([5.0], 0), ([3], 0), (Y, 85))
    dbesks(([0.5], 0), ([1.0], 0), ([2], 0), (Y, 88))
    Y[90] = dai(([0.5], 0))
    Y[91] = dai(([2.5], 0))
    Y[92] = daie(([0.5], 0))
    Y[93] = daie(([2.5], 0))
    Y[94] = dbi(([0.5], 0))
    Y[95] = dbi(([1.5], 0))
    Y[96] = dbie(([0.5], 0))
    Y[97] = dbie(([2.5], 0))
    Y[98] = dchu(([1.0], 0), ([2.0], 0), ([4.0], 0))
    Y[99] = dchu(([5.0/6.0], 0), ([5.0/3.0], 0), ([4.0/3.0], 0))
    Y[100] = dchu(([0.75], 0), ([0.75], 0), ([2.5], 0))
    Y[101] = dchu(([1.0], 0), ([1.0], 0), ([1.5], 0))
    Y[102] = dchu(([1.0], 0), ([1.0], 0), ([1.0], 0))
    Y[103] = dchu(([1.0], 0), ([1.0], 0), ([-log(0.5)], 0))
    Y[104] = dchu(([0.5], 0), ([0.5], 0), ([1.0], 0))
    ERRMAX = d1mach(([4], 0))
    ERRTOL = sqrt(ERRMAX)
    for I in range(1, 106):
        ABSERR = abs(V[I-1] - Y[I-1])
        RELERR = ABSERR/abs(V[I-1])
        ERRMAX = max(RELERR, ERRMAX)
        if RELERR > ERRTOL and KPRINT >= 2:
            _io.write(LUN, "' For I  = ', I3, '  test fails with RELERR  = ',                 D38.30, '  and ABSERR  = ', D38.30", [I, RELERR, ABSERR])
    IPASS_[oIPASS] = 0
    if ERRMAX <= ERRTOL:
        IPASS_[oIPASS] = 1
    if IPASS_[oIPASS] != 0 and KPRINT >= 2:
        _io.write(LUN, "' Double precision Fullerton special function ',                  ' routines o.k.'", [])
    return
