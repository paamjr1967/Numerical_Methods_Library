from .._rt import _pow
from .d1mach import d1mach

WG = [0.0, 0.1294849661688697, 0.0, 0.2797053914892767, 0.0, 0.3818300505051189, 0.0, 0.4179591836734694]
WGK = [0.02293532201052922, 0.06309209262997854, 0.1047900103222502, 0.1406532597155259, 0.1690047266392679, 
    0.1903505780647854, 0.2044329400752989, 0.2094821410847278]
XGK = [0.9914553711208126, 0.9491079123427585, 0.8648644233597691, 0.7415311855993943, 0.5860872354676911, 
    0.4058451513773972, 0.2077849550078985, 0.0]

def dqk15i(_F, _BOUN, _INF, _A, _B, _RESULT, _ABSERR, _RESABS, _RESASC):
    """The original (infinite integration range is mapped onto the interval (0,1) and (A,B) is a part of (0,1). it is the purpose to compute I = Integral of transformed integrand over (A,B), J = Integral of ABS(Transformed Integrand) over (A,B)."""
    BOUN = _BOUN[0][_BOUN[1]]
    INF = _INF[0][_INF[1]]
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    RESULT_, oRESULT = _RESULT
    ABSERR_, oABSERR = _ABSERR
    RESABS_, oRESABS = _RESABS
    RESASC_, oRESASC = _RESASC
    TABSC1_ = [0.0]
    TABSC2_ = [0.0]
    ABSC = ABSC1 = ABSC2 = CENTR = DINF = EPMACH = FC = FSUM = FVAL1 = FVAL2 = HLGTH = RESG = 0.0
    RESK = RESKH = UFLOW = 0.0
    J = 0
    FV1 = [0.0]*7
    FV2 = [0.0]*7
    EPMACH = d1mach(([4], 0))
    UFLOW = d1mach(([1], 0))
    DINF = float(min(1, INF))
    CENTR = 0.5*(A + B)
    HLGTH = 0.5*(B - A)
    TABSC1_[0] = BOUN + DINF*(1.0 - CENTR)/CENTR
    FVAL1 = _F((TABSC1_, 0))
    if INF == 2:
        FVAL1 = FVAL1 + _F(([-TABSC1_[0]], 0))
    FC = FVAL1/CENTR/CENTR
    RESG = WG[7]*FC
    RESK = WGK[7]*FC
    RESABS_[oRESABS] = abs(RESK)
    for J in range(1, 8):
        ABSC = HLGTH*XGK[J-1]
        ABSC1 = CENTR - ABSC
        ABSC2 = CENTR + ABSC
        TABSC1_[0] = BOUN + DINF*(1.0 - ABSC1)/ABSC1
        TABSC2_[0] = BOUN + DINF*(1.0 - ABSC2)/ABSC2
        FVAL1 = _F((TABSC1_, 0))
        FVAL2 = _F((TABSC2_, 0))
        if INF == 2:
            FVAL1 = FVAL1 + _F(([-TABSC1_[0]], 0))
        if INF == 2:
            FVAL2 = FVAL2 + _F(([-TABSC2_[0]], 0))
        FVAL1 = FVAL1/ABSC1/ABSC1
        FVAL2 = FVAL2/ABSC2/ABSC2
        FV1[J-1] = FVAL1
        FV2[J-1] = FVAL2
        FSUM = FVAL1 + FVAL2
        RESG = RESG + WG[J-1]*FSUM
        RESK = RESK + WGK[J-1]*FSUM
        RESABS_[oRESABS] = RESABS_[oRESABS] + WGK[J-1]*(abs(FVAL1) + abs(FVAL2))
    RESKH = RESK*0.5
    RESASC_[oRESASC] = WGK[7]*abs(FC - RESKH)
    for J in range(1, 8):
        RESASC_[oRESASC] = RESASC_[oRESASC] + WGK[J-1]*(abs(FV1[J-1] - RESKH) + abs(FV2[J-1] - RESKH))
    RESULT_[oRESULT] = RESK*HLGTH
    RESASC_[oRESASC] = RESASC_[oRESASC]*HLGTH
    RESABS_[oRESABS] = RESABS_[oRESABS]*HLGTH
    ABSERR_[oABSERR] = abs((RESK - RESG)*HLGTH)
    if RESASC_[oRESASC] != 0.0 and ABSERR_[oABSERR] != 0.0:
        ABSERR_[oABSERR] = RESASC_[oRESASC]*min(1.0, _pow(200.0*ABSERR_[oABSERR]/RESASC_[oRESASC], 1.5))
    if RESABS_[oRESABS] > UFLOW/(50.0*EPMACH):
        ABSERR_[oABSERR] = max(EPMACH*50.0*RESABS_[oRESABS], ABSERR_[oABSERR])
    return
