from .._rt import _io, sqrt
from ..routines.c0lgmc import c0lgmc
from ..routines.cacos import cacos
from ..routines.cacosh import cacosh
from ..routines.casin import casin
from ..routines.casinh import casinh
from ..routines.catan import catan
from ..routines.catan2 import catan2
from ..routines.catanh import catanh
from ..routines.cbeta import cbeta
from ..routines.ccbrt import ccbrt
from ..routines.ccosh import ccosh
from ..routines.ccot import ccot
from ..routines.cexprl import cexprl
from ..routines.cgamma import cgamma
from ..routines.cgamr import cgamr
from ..routines.clbeta import clbeta
from ..routines.clngam import clngam
from ..routines.clnrel import clnrel
from ..routines.clog10 import clog10
from ..routines.cpsi import cpsi
from ..routines.csinh import csinh
from ..routines.ctan import ctan
from ..routines.ctanh import ctanh
from ..routines.r1mach import r1mach

SQRT2 = 1.4142135623730951
SQRT3 = 1.7320508075688772
PI = 3.141592653589793
C1 = complex(1.0, 0.0)
CI = complex(0.0, 1.0)
C = [complex(1.2169902811787, 0.326091563038355), complex(0.866025403784438, 0.5), 
    complex(0.520802437952465, -1.96048071390002), complex(0.599865470357589, 1.13287925945897), 
    complex(0.970930856437313, -1.13287925945897), complex(1.0499938888424, 1.96048071389998), 
    complex(0.0313314753080534, 0.0541264220944095), complex(-0.785398163397449, 0.658478948462413), 
    complex(-0.785398163397449, -0.658478948462413), complex(0.785398163397449, -0.658478948462413), 
    complex(0.0313314753080534, 0.0541264220944095), complex(-0.0313314753080534, 0.0541264220944095), 
    complex(1.83048772171245, 0.0), complex(-0.0757236713834364, -0.961745759068982), 
    complex(-0.0813630257280238, 1.03336966511721), complex(0.546302489843789, 0.0), 
    complex(0.15051499783199, -0.341094088460459), complex(0.30102999566398, 0.227396058973639), 
    complex(0.0, 0.636619772367581), complex(1.37802461354738, 0.90933067363148), 
    complex(0.0303123109082158, -0.244978663126864), complex(0.693147180559947, 0.523598775598298), 
    complex(-1.528570919481, 1.14371774040242), complex(1.44363547517882, 1.5707963267949), 
    complex(-1.0, 0.0), complex(1.81878614736412, 0.586225017697977), 
    complex(0.402359478108525, 1.01722196789785), complex(0.549306144334055, -1.5707963267949), 
    complex(0.0, -1.1752011936438), complex(-0.642148124715515, -1.06860742138277), 
    complex(0.39751530684913, 1.04467701612914), complex(-1.1752011936438, 0.0), 
    complex(-1.16673625724091, -0.243458201185722), complex(0.761594155955766, 0.0), 
    complex(0.0365427607174532, -0.061288130892281), complex(0.00896860330225849, 0.0244804656578857), 
    complex(1.77245385090552, 0.0), complex(0.300694617260656, -0.424967879433124), 
    complex(1.10951302025214, -1.56806064476794), complex(1.83074439659052, 0.569607641036682), 
    complex(-3.40863758923258, 1.42127515954291), complex(-1.56059525546301, 1.52533527872833), 
    complex(-0.211272372936533, -0.765528316537801), complex(0.0380273164249058, -0.286343074460341), 
    complex(-2.68079774264798, 1.30151697855085), complex(-1.64841998888369, 0.785398163397448), 
    complex(-1.96351002602143, 0.0), complex(1.61278484461574, 1.47079632679497)]

def cfnck(_LUN, _KPRINT, _IPASS):
    """Quick check for the complex Fullerton special functions."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    I = 0
    ERRMAX = ERRTOL = ABSERR = RELERR = 0.0
    W = [complex(0.0, 0.0)]*348
    W[0] = ccbrt(([SQRT2*(1.0 + CI)], 0))
    W[1] = ccbrt(([CI], 0))
    W[2] = cacos(([PI + SQRT3*CI], 0))
    W[3] = cacos(([SQRT2 - 0.25*PI*CI], 0))
    W[4] = casin(([SQRT2 - 0.25*PI*CI], 0))
    W[5] = casin(([PI + SQRT3*CI], 0))
    W[6] = catan(([0.03125 + 0.0541265877365273*CI], 0))
    W[7] = catan(([-0.5 + 0.866025403784438*CI], 0))
    W[8] = catan2(([-0.5 - 0.866025403784438*CI], 0), ([C1], 0))
    W[9] = catan2(([0.5 - 0.866025403784438*CI], 0), ([C1], 0))
    W[10] = catan2(([0.03125 + 0.0541265877365273*CI], 0), ([C1], 0))
    W[11] = catan2(([-0.03125 + 0.0541265877365273*CI], 0), ([C1], 0))
    W[12] = ccot(([0.5 + 0.0*CI], 0))
    W[13] = ccot(([-1.0 + 0.5*PI*CI], 0))
    W[14] = ctan(([-1.0 + 0.5*PI*CI], 0))
    W[15] = ctan(([0.5 + 0.0*CI], 0))
    W[16] = clog10(([1.0 - CI], 0))
    W[17] = clog10(([SQRT3 + CI], 0))
    W[18] = cexprl(([PI*CI], 0))
    W[19] = cexprl(([1.0 + CI], 0))
    W[20] = clnrel(([-(0.25*CI)], 0))
    W[21] = clnrel(([SQRT3 - 1.0 + CI], 0))
    W[22] = cacosh(([1.0 - 2.0*CI], 0))
    W[23] = cacosh(([2.0*CI], 0))
    W[24] = casinh(([-1.1752011936438 + 0.0*CI], 0))
    W[25] = casinh(([2.5 + 1.75*CI], 0))
    W[26] = catanh(([1.0 + 1.0*CI], 0))
    W[27] = catanh(([2.0 + 0.0*CI], 0))
    W[28] = ccosh(([1.0 - 0.5*PI*CI], 0))
    W[29] = ccosh(([-1.0 + 2.0*CI], 0))
    W[30] = csinh(([1.0 - 1.0/PI + CI], 0))
    W[31] = csinh(([1.0 + PI*CI], 0))
    W[32] = ctanh(([-1.0 + 2.0*CI], 0))
    W[33] = ctanh(([1.0 + PI*CI], 0))
    W[34] = c0lgmc(([0.5 + 0.5*CI], 0))
    W[35] = c0lgmc(([1.0 - 1.0*CI], 0))
    W[36] = cgamma(([0.5 + 0.0*CI], 0))
    W[37] = cgamma(([0.5 + CI], 0))
    W[38] = cgamr(([0.5 - CI], 0))
    W[39] = cgamr(([1.0 + CI], 0))
    W[40] = clngam(([1.1 + 3.2*CI], 0))
    W[41] = clngam(([1.9 + 2.4*CI], 0))
    W[42] = cbeta(([1.0 + CI], 0), ([1.0 + CI], 0))
    W[43] = cbeta(([2.0 - CI], 0), ([0.5 + CI], 0))
    W[44] = clbeta(([2.0 + CI], 0), ([1.0 - 2.0*CI], 0))
    W[45] = clbeta(([1.0 - CI], 0), ([2.0 + CI], 0))
    W[46] = cpsi(([0.5 + 0.0*CI], 0))
    W[47] = cpsi(([1.0 + 5.0*CI], 0))
    ERRMAX = r1mach(([4], 0))
    ERRTOL = sqrt(ERRMAX)
    for I in range(1, 49):
        ABSERR = abs(C[I-1] - W[I-1])
        RELERR = ABSERR/abs(C[I-1])
        ERRMAX = max(RELERR, ERRMAX)
        if RELERR > ERRTOL and KPRINT >= 2:
            _io.write(LUN, "' For I  = ', I3, '  test fails with RELERR  = ',                 E38.30, '  and ABSERR  = ', E38.30", [I, RELERR, ABSERR])
    IPASS_[oIPASS] = 0
    if ERRMAX <= ERRTOL:
        IPASS_[oIPASS] = 1
    if IPASS_[oIPASS] != 0 and KPRINT >= 2:
        _io.write(LUN, "' Complex Fullerton special function routines o.k.'", [])
    return
