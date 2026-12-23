from .._rt import _pow
from .d1mach import d1mach
from .xermsg import xermsg

W10 = [0.06667134430868814, 0.1494513491505806, 0.21908636251598204, 0.26926671930999635, 0.29552422471475287]
W21A = [0.032558162307964725, 0.07503967481091996, 0.10938715880229764, 0.13470921731147334, 
    0.14773910490133849]
W21B = [0.011694638867371874, 0.054755896574351995, 0.0931254545836976, 0.12349197626206584, 
    0.14277593857706009, 0.1494455540029169]
W43A = [0.016296734289666565, 0.0375228761208695, 0.05469490205825544, 0.06735541460947808, 0.07387019963239395, 
    0.005768556059769796, 0.027371890593248842, 0.04656082691042883, 0.06174499520144257, 
    0.07138726726869339]
W43B = [0.001844477640212414, 0.010798689585891651, 0.021895363867795427, 0.032597463975345686, 
    0.04216313793519181, 0.050741939600184575, 0.05837939554261925, 0.06474640495144589, 
    0.06956619791235648, 0.07282444147183322, 0.07450775101417512, 0.07472214751740301]
W87A = [0.008148377384149173, 0.018761438201562824, 0.027347451050052287, 0.03367770731163793, 
    0.036935099820427905, 0.0028848724302115306, 0.013685946022712702, 0.02328041350288831, 
    0.03087249761171336, 0.03569363363941877, 0.0009152833452022414, 0.005399280219300471, 
    0.01094767960111893, 0.016298731696787336, 0.021081568889203834, 0.025370969769253827, 
    0.029189697756475754, 0.03237320246720279, 0.034783098950365146, 0.03641222073135179, 
    0.037253875503047706]
W87B = [0.00027414556376207234, 0.0018071241550579428, 0.0040968692827591646, 0.006758290051847379, 
    0.009549957672201646, 0.012329447652244854, 0.015010447346388952, 0.01754896798624319, 
    0.019938037786440887, 0.022194935961012286, 0.024339147126000805, 0.026374505414839208, 
    0.0282869107887712, 0.030052581128092695, 0.03164675137143993, 0.033050413419978504, 
    0.034255099704226064, 0.03526241266015668, 0.0360769896228887, 0.03669860449845609, 
    0.037120549269832576, 0.03733422875193504, 0.037361073762679026]
X1 = [0.9739065285171717, 0.8650633666889845, 0.6794095682990244, 0.4333953941292472, 0.14887433898163122]
X2 = [0.9956571630258081, 0.9301574913557082, 0.7808177265864169, 0.5627571346686047, 0.2943928627014602]
X3 = [0.999333360901932, 0.9874334029080889, 0.9548079348142663, 0.9001486957483283, 0.8251983149831141, 
    0.732148388989305, 0.6228479705377252, 0.4994795740710565, 0.36490166134658075, 0.2222549197766013, 
    0.07465061746138332]
X4 = [0.9999029772627293, 0.9979898959866788, 0.9921754978606873, 0.9813581635727128, 0.9650576238583847, 
    0.9431676131336706, 0.9158064146855072, 0.8832216577713164, 0.8457107484624157, 0.8035576580352309, 
    0.7570057306854956, 0.7062732097873218, 0.6515894665011779, 0.5932233740579611, 0.531493605970832, 
    0.46676362304202285, 0.3994248478592188, 0.3298748771061883, 0.25850355920216156, 0.18569539656834666, 
    0.11184221317990747, 0.03735212339461987]

def dqng(_F, _A, _B, _EPSABS, _EPSREL, _RESULT, _ABSERR, _NEVAL, _IER):
    """The routine calculates an approximation result to a given definite integral I = integral of F over (A,B), hopefully satisfying following claim for accuracy ABS(I-RESULT).LE.MAX(EPSABS,EPSREL*ABS(I))."""
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    EPSABS = _EPSABS[0][_EPSABS[1]]
    EPSREL = _EPSREL[0][_EPSREL[1]]
    RESULT_, oRESULT = _RESULT
    ABSERR_, oABSERR = _ABSERR
    NEVAL_, oNEVAL = _NEVAL
    IER_, oIER = _IER
    CENTR_ = [0.0]
    ABSC = DHLGTH = EPMACH = FCENTR = FVAL = FVAL1 = FVAL2 = HLGTH = RES10 = RES21 = RES43 = RES87 = 0.0
    RESABS = RESASC = RESKH = UFLOW = 0.0
    IPX = K = L = 0
    FV1 = [0.0]*5
    FV2 = [0.0]*5
    FV3 = [0.0]*5
    FV4 = [0.0]*5
    SAVFUN = [0.0]*21
    EPMACH = d1mach(([4], 0))
    UFLOW = d1mach(([1], 0))
    RESULT_[oRESULT] = 0.0
    ABSERR_[oABSERR] = 0.0
    NEVAL_[oNEVAL] = 0
    IER_[oIER] = 6
    if EPSABS <= 0.0 and EPSREL < max(50.0*EPMACH, 5e-29):
        xermsg((['SLATEC'], 0), (['DQNG'], 0), (['ABNORMAL RETURN'], 0), _IER, ([0], 0))
        return
    HLGTH = 0.5*(B - A)
    DHLGTH = abs(HLGTH)
    CENTR_[0] = 0.5*(B + A)
    FCENTR = _F((CENTR_, 0))
    NEVAL_[oNEVAL] = 21
    IER_[oIER] = 1
    for L in range(1, 4):
        _p1 = 0
        while True:
            if _p1 == 0:
                _t2 = L
                if _t2 == 1:
                    _p1 = 5
                    continue
                if _t2 == 2:
                    _p1 = 25
                    continue
                if _t2 == 3:
                    _p1 = 45
                    continue
                _p1 = 5
            if _p1 == 5:
                RES10 = 0.0
                RES21 = W21B[5]*FCENTR
                RESABS = W21B[5]*abs(FCENTR)
                for K in range(1, 6):
                    ABSC = HLGTH*X1[K-1]
                    FVAL1 = _F(([CENTR_[0] + ABSC], 0))
                    FVAL2 = _F(([CENTR_[0] - ABSC], 0))
                    FVAL = FVAL1 + FVAL2
                    RES10 = RES10 + W10[K-1]*FVAL
                    RES21 = RES21 + W21A[K-1]*FVAL
                    RESABS = RESABS + W21A[K-1]*(abs(FVAL1) + abs(FVAL2))
                    SAVFUN[K-1] = FVAL
                    FV1[K-1] = FVAL1
                    FV2[K-1] = FVAL2
                IPX = 5
                for K in range(1, 6):
                    IPX = IPX + 1
                    ABSC = HLGTH*X2[K-1]
                    FVAL1 = _F(([CENTR_[0] + ABSC], 0))
                    FVAL2 = _F(([CENTR_[0] - ABSC], 0))
                    FVAL = FVAL1 + FVAL2
                    RES21 = RES21 + W21B[K-1]*FVAL
                    RESABS = RESABS + W21B[K-1]*(abs(FVAL1) + abs(FVAL2))
                    SAVFUN[IPX-1] = FVAL
                    FV3[K-1] = FVAL1
                    FV4[K-1] = FVAL2
                RESULT_[oRESULT] = RES21*HLGTH
                RESABS = RESABS*DHLGTH
                RESKH = 0.5*RES21
                RESASC = W21B[5]*abs(FCENTR - RESKH)
                for K in range(1, 6):
                    RESASC = RESASC + W21A[K-1]*(abs(FV1[K-1] - RESKH) + abs(FV2[K-1] - RESKH)) + W21B[K-1]*(abs(FV3[K-1] - RESKH) + abs(FV4[K-1] - RESKH))
                ABSERR_[oABSERR] = abs((RES21 - RES10)*HLGTH)
                RESASC = RESASC*DHLGTH
                _p1 = 65
                continue
            if _p1 == 25:
                RES43 = W43B[11]*FCENTR
                NEVAL_[oNEVAL] = 43
                for K in range(1, 11):
                    RES43 = RES43 + SAVFUN[K-1]*W43A[K-1]
                for K in range(1, 12):
                    IPX = IPX + 1
                    ABSC = HLGTH*X3[K-1]
                    FVAL = _F(([ABSC + CENTR_[0]], 0)) + _F(([CENTR_[0] - ABSC], 0))
                    RES43 = RES43 + FVAL*W43B[K-1]
                    SAVFUN[IPX-1] = FVAL
                RESULT_[oRESULT] = RES43*HLGTH
                ABSERR_[oABSERR] = abs((RES43 - RES21)*HLGTH)
                _p1 = 65
                continue
            if _p1 == 45:
                RES87 = W87B[22]*FCENTR
                NEVAL_[oNEVAL] = 87
                for K in range(1, 22):
                    RES87 = RES87 + SAVFUN[K-1]*W87A[K-1]
                for K in range(1, 23):
                    ABSC = HLGTH*X4[K-1]
                    RES87 = RES87 + W87B[K-1]*(_F(([ABSC + CENTR_[0]], 0)) + _F(([CENTR_[0] - ABSC], 0)))
                RESULT_[oRESULT] = RES87*HLGTH
                ABSERR_[oABSERR] = abs((RES87 - RES43)*HLGTH)
                _p1 = 65
            if _p1 == 65:
                if RESASC != 0.0 and ABSERR_[oABSERR] != 0.0:
                    ABSERR_[oABSERR] = RESASC*min(1.0, _pow(200.0*ABSERR_[oABSERR]/RESASC, 1.5))
                if RESABS > UFLOW/(50.0*EPMACH):
                    ABSERR_[oABSERR] = max(EPMACH*50.0*RESABS, ABSERR_[oABSERR])
                if ABSERR_[oABSERR] <= max(EPSABS, EPSREL*abs(RESULT_[oRESULT])):
                    IER_[oIER] = 0
                if IER_[oIER] == 0:
                    return
            break
    xermsg((['SLATEC'], 0), (['DQNG'], 0), (['ABNORMAL RETURN'], 0), _IER, ([0], 0))
    return
