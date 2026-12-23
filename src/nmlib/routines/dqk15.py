from .._rt import _pow
from .d1mach import d1mach

WG = [0.1294849661688697, 0.27970539148927664, 0.3818300505051189, 0.4179591836734694]
WGK = [0.022935322010529224, 0.06309209262997856, 0.10479001032225019, 0.14065325971552592, 0.1690047266392679, 
    0.19035057806478542, 0.20443294007529889, 0.20948214108472782]
XGK = [0.9914553711208126, 0.9491079123427585, 0.8648644233597691, 0.7415311855993945, 0.5860872354676911, 
    0.4058451513773972, 0.20778495500789848, 0.0]

def dqk15(_F, _A, _B, _RESULT, _ABSERR, _RESABS, _RESASC):
    """To compute I = Integral of F over (A,B), with error estimate J = integral of ABS(F) over (A,B)"""
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    RESULT_, oRESULT = _RESULT
    ABSERR_, oABSERR = _ABSERR
    RESABS_, oRESABS = _RESABS
    RESASC_, oRESASC = _RESASC
    CENTR_ = [0.0]
    ABSC = DHLGTH = EPMACH = FC = FSUM = FVAL1 = FVAL2 = HLGTH = RESG = RESK = RESKH = UFLOW = 0.0
    J = JTW = JTWM1 = 0
    FV1 = [0.0]*7
    FV2 = [0.0]*7
    EPMACH = d1mach(([4], 0))
    UFLOW = d1mach(([1], 0))
    CENTR_[0] = 0.5*(A + B)
    HLGTH = 0.5*(B - A)
    DHLGTH = abs(HLGTH)
    FC = _F((CENTR_, 0))
    RESG = FC*WG[3]
    RESK = FC*WGK[7]
    RESABS_[oRESABS] = abs(RESK)
    for J in range(1, 4):
        JTW = J*2
        ABSC = HLGTH*XGK[JTW-1]
        FVAL1 = _F(([CENTR_[0] - ABSC], 0))
        FVAL2 = _F(([CENTR_[0] + ABSC], 0))
        FV1[JTW-1] = FVAL1
        FV2[JTW-1] = FVAL2
        FSUM = FVAL1 + FVAL2
        RESG = RESG + WG[J-1]*FSUM
        RESK = RESK + WGK[JTW-1]*FSUM
        RESABS_[oRESABS] = RESABS_[oRESABS] + WGK[JTW-1]*(abs(FVAL1) + abs(FVAL2))
    for J in range(1, 5):
        JTWM1 = J*2 - 1
        ABSC = HLGTH*XGK[JTWM1-1]
        FVAL1 = _F(([CENTR_[0] - ABSC], 0))
        FVAL2 = _F(([CENTR_[0] + ABSC], 0))
        FV1[JTWM1-1] = FVAL1
        FV2[JTWM1-1] = FVAL2
        FSUM = FVAL1 + FVAL2
        RESK = RESK + WGK[JTWM1-1]*FSUM
        RESABS_[oRESABS] = RESABS_[oRESABS] + WGK[JTWM1-1]*(abs(FVAL1) + abs(FVAL2))
    RESKH = RESK*0.5
    RESASC_[oRESASC] = WGK[7]*abs(FC - RESKH)
    for J in range(1, 8):
        RESASC_[oRESASC] = RESASC_[oRESASC] + WGK[J-1]*(abs(FV1[J-1] - RESKH) + abs(FV2[J-1] - RESKH))
    RESULT_[oRESULT] = RESK*HLGTH
    RESABS_[oRESABS] = RESABS_[oRESABS]*DHLGTH
    RESASC_[oRESASC] = RESASC_[oRESASC]*DHLGTH
    ABSERR_[oABSERR] = abs((RESK - RESG)*HLGTH)
    if RESASC_[oRESASC] != 0.0 and ABSERR_[oABSERR] != 0.0:
        ABSERR_[oABSERR] = RESASC_[oRESASC]*min(1.0, _pow(200.0*ABSERR_[oABSERR]/RESASC_[oRESASC], 1.5))
    if RESABS_[oRESABS] > UFLOW/(50.0*EPMACH):
        ABSERR_[oABSERR] = max(EPMACH*50.0*RESABS_[oRESABS], ABSERR_[oABSERR])
    return
