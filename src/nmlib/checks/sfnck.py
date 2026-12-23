from .._rt import _io, log, sqrt
from ..routines.acosh import acosh
from ..routines.ai import ai
from ..routines.aie import aie
from ..routines.ali import ali
from ..routines.alnrel import alnrel
from ..routines.asinh import asinh
from ..routines.atanh import atanh
from ..routines.besi0 import besi0
from ..routines.besi0e import besi0e
from ..routines.besi1 import besi1
from ..routines.besi1e import besi1e
from ..routines.besj0 import besj0
from ..routines.besj1 import besj1
from ..routines.besk0 import besk0
from ..routines.besk0e import besk0e
from ..routines.besk1 import besk1
from ..routines.besk1e import besk1e
from ..routines.beskes import beskes
from ..routines.besks import besks
from ..routines.besy0 import besy0
from ..routines.besy1 import besy1
from ..routines.beta import beta
from ..routines.betai import betai
from ..routines.bi import bi
from ..routines.bie import bie
from ..routines.binom import binom
from ..routines.cbrt import cbrt
from ..routines.chu import chu
from ..routines.cosdg import cosdg
from ..routines.cot import cot
from ..routines.daws import daws
from ..routines.e1 import e1
from ..routines.ei import ei
from ..routines.erf import erf
from ..routines.exprel import exprel
from ..routines.fac import fac
from ..routines.gami import gami
from ..routines.gamic import gamic
from ..routines.gamit import gamit
from ..routines.gamma import gamma
from ..routines.gamr import gamr
from ..routines.poch import poch
from ..routines.poch1 import poch1
from ..routines.psi import psi
from ..routines.r1mach import r1mach
from ..routines.r9atn1 import r9atn1
from ..routines.r9ln2r import r9ln2r
from ..routines.sindg import sindg
from ..routines.spenc import spenc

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

def sfnck(_LUN, _KPRINT, _IPASS):
    """Quick check for the single precision Fullerton special functions."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    I = 0
    ERRMAX = ERRTOL = ABSERR = RELERR = 0.0
    Y = [0.0]*405
    Y[0] = binom(([35], 0), ([12], 0))
    Y[1] = binom(([50], 0), ([15], 0))
    Y[2] = fac(([15], 0))
    Y[3] = fac(([31], 0))
    Y[4] = cbrt(([-8.0], 0))
    Y[5] = cbrt(([995030.624365704], 0))
    Y[6] = cosdg(([30.0], 0))
    Y[7] = cosdg(([135.0], 0))
    Y[8] = cot(([1.0], 0))
    Y[9] = cot(([-0.5], 0))
    Y[10] = r9atn1(([0.5], 0))
    Y[11] = r9atn1(([2.0], 0))
    Y[12] = sindg(([30.0], 0))
    Y[13] = sindg(([135.0], 0))
    Y[14] = alnrel(([0.147], 0))
    Y[15] = alnrel(([-1e-06], 0))
    Y[16] = exprel(([0.0025], 0))
    Y[17] = exprel(([-0.01], 0))
    Y[18] = r9ln2r(([0.5], 0))
    Y[19] = r9ln2r(([1.0], 0))
    Y[20] = acosh(([1.0061793164909483], 0))
    Y[21] = acosh(([11.591953275523908], 0))
    Y[22] = asinh(([0.10000000010129514], 0))
    Y[23] = asinh(([-1.4999999994824063], 0))
    Y[24] = atanh(([-0.110657208041384], 0))
    Y[25] = atanh(([0.9899999999927913], 0))
    Y[26] = ali(([0.5], 0))
    Y[27] = ali(([2.0], 0))
    Y[28] = e1(([0.5], 0))
    Y[29] = e1(([1.5], 0))
    Y[30] = ei(([0.5], 0))
    Y[31] = ei(([1.0], 0))
    Y[32] = spenc(([0.5], 0))
    Y[33] = spenc(([1.0], 0))
    Y[34] = gamma(([1.5], 0))
    Y[35] = gamma(([-0.5], 0))*gamma(([1.5], 0))
    Y[36] = gamr(([-1.5], 0))*gamr(([2.5], 0))
    Y[37] = gamr(([10.5], 0))
    Y[38] = poch(([-0.5], 0), ([1.5], 0))
    Y[39] = poch(([0.5], 0), ([3.0], 0))
    Y[40] = poch1(([0.5], 0), ([2.5], 0))
    Y[41] = poch1(([10.5], 0), ([2.0], 0))
    Y[42] = beta(([0.5], 0), ([1.5], 0))
    Y[43] = beta(([5.5], 0), ([5.5], 0))
    Y[44] = psi(([2.0], 0))
    Y[45] = psi(([10.5], 0))
    Y[46] = gami(([1.0], 0), ([8.85], 0))
    Y[47] = gami(([2.0], 0), ([3.75], 0))
    Y[48] = gamic(([1.0], 0), ([2.0], 0))
    Y[49] = gamic(([2.0], 0), ([10.4], 0))
    Y[50] = gamit(([1.0], 0), ([0.5], 0))
    Y[51] = gamit(([2.0], 0), ([3.75], 0))
    Y[52] = betai(([0.5], 0), ([2.0], 0), ([1.5], 0))
    Y[53] = betai(([0.25], 0), ([1.5], 0), ([2.0], 0))
    Y[54] = erf(([0.5], 0))
    Y[55] = erf(([1.125], 0))
    Y[56] = daws(([0.5], 0))
    Y[57] = daws(([1.84], 0))
    Y[58] = besj0(([5.0], 0))
    Y[59] = besj0(([2.0], 0))
    Y[60] = besj1(([5.0], 0))
    Y[61] = besj1(([2.0], 0))
    Y[62] = besy0(([2.0], 0))
    Y[63] = besy0(([5.0], 0))
    Y[64] = besy1(([5.0], 0))
    Y[65] = besy1(([2.0], 0))
    Y[66] = besi0(([2.0], 0))
    Y[67] = besi0(([5.0], 0))
    Y[68] = besi1(([2.0], 0))
    Y[69] = besi1(([5.0], 0))
    Y[70] = besk0(([2.0], 0))
    Y[71] = besk0(([5.0], 0))
    Y[72] = besk1(([2.0], 0))
    Y[73] = besk1(([5.0], 0))
    Y[74] = besi0e(([2.0], 0))
    Y[75] = besi0e(([5.0], 0))
    Y[76] = besi1e(([5.0], 0))
    Y[77] = besi1e(([2.0], 0))
    Y[78] = besk0e(([2.0], 0))
    Y[79] = besk0e(([5.0], 0))
    Y[80] = besk1e(([5.0], 0))
    Y[81] = besk1e(([2.0], 0))
    beskes(([0.5], 0), ([2.0], 0), ([3], 0), (Y, 82))
    beskes(([0.5], 0), ([5.0], 0), ([3], 0), (Y, 85))
    besks(([0.5], 0), ([1.0], 0), ([2], 0), (Y, 88))
    Y[90] = ai(([0.5], 0))
    Y[91] = ai(([2.5], 0))
    Y[92] = aie(([0.5], 0))
    Y[93] = aie(([2.5], 0))
    Y[94] = bi(([0.5], 0))
    Y[95] = bi(([1.5], 0))
    Y[96] = bie(([0.5], 0))
    Y[97] = bie(([2.5], 0))
    Y[98] = chu(([1.0], 0), ([2.0], 0), ([4.0], 0))
    Y[99] = chu(([5.0/6.0], 0), ([5.0/3.0], 0), ([4.0/3.0], 0))
    Y[100] = chu(([0.75], 0), ([0.75], 0), ([2.5], 0))
    Y[101] = chu(([1.0], 0), ([1.0], 0), ([1.5], 0))
    Y[102] = chu(([1.0], 0), ([1.0], 0), ([1.0], 0))
    Y[103] = chu(([1.0], 0), ([1.0], 0), ([-log(0.5)], 0))
    Y[104] = chu(([0.5], 0), ([0.5], 0), ([1.0], 0))
    ERRMAX = r1mach(([4], 0))
    ERRTOL = sqrt(ERRMAX)
    for I in range(1, 106):
        ABSERR = abs(V[I-1] - Y[I-1])
        RELERR = ABSERR/abs(V[I-1])
        ERRMAX = max(RELERR, ERRMAX)
        if RELERR > ERRTOL and KPRINT >= 2:
            _io.write(LUN, "' For I  = ', I3, '  test fails with RELERR  = ',                 E38.30, '  and ABSERR  = ', E38.30", [I, RELERR, ABSERR])
    IPASS_[oIPASS] = 0
    if ERRMAX <= ERRTOL:
        IPASS_[oIPASS] = 1
    if IPASS_[oIPASS] != 0 and KPRINT >= 2:
        _io.write(LUN, "' Single precision Fullerton special function ',                  ' routines o.k.'", [])
    return
