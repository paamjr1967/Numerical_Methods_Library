from .._rt import exp, log, sqrt
from .csevl import csevl
from .gamma import gamma
from .inits import inits
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
EULER = 0.5772156649015329
SQPI2 = 1.2533141373155003
ALN2 = 0.6931471805599453
NTC0K_ = [0]
NTZNU1_ = [0]
XNUSML_ = [0.0]
XSML_ = [0.0]
ALNSML_ = [0.0]
ALNBIG_ = [0.0]
ALNEPS_ = [0.0]
C0KCS = [0.060183057242626105, -0.15364871433017285, -0.011751176008210492, -0.000852487888919795, 
    -6.1329838767496e-05, -4.405228124551e-06, -3.16312467283e-07, -2.2710719382e-08, -1.63056446e-09, 
    -1.17069392e-10, -8.405206e-12, -6.03466e-13, -4.3326e-14, -3.11e-15, -2.23e-16, -1.6e-17]
ZNU1CS = [0.20330675699419173, 0.14007793341321978, 0.007916796961001614, 0.000339801182532104, 
    1.1741975688989e-05, 3.39357570612e-07, 8.425941769e-09, 1.83336677e-10, 3.549698e-12, 6.1903e-14, 
    9.81e-16, 1.4e-17]

def r9knus(_XNU, _X, _BKNU, _BKNU1, _ISWTCH):
    """Compute Bessel functions EXP(X)*K-SUB-XNU(X) and EXP(X)* K-SUB-XNU+1(X) for 0.0 .LE. XNU .LT. 1.0."""
    XNU = _XNU[0][_XNU[1]]
    X = _X[0][_X[1]]
    BKNU_, oBKNU = _BKNU
    BKNU1_, oBKNU1 = _BKNU1
    ISWTCH_, oISWTCH = _ISWTCH
    V = ALNZ = VLNZ = X2TOV = ZTOV = A0 = B0 = C0 = Z = XI = BKNUD = EXPX = 0.0
    BKNU0 = SQRTX = AN = BN = XMU = RESULT = X2N = QQ = P1 = P2 = P3 = 0.0
    NTERMS = I = II = INU = N = 0
    ALPHA = [0.0]*15
    BETA = [0.0]*15
    A = [0.0]*15
    if FIRST_[0]:
        NTC0K_[0] = inits((C0KCS, 0), ([16], 0), ([0.1*r1mach(([3], 0))], 0))
        NTZNU1_[0] = inits((ZNU1CS, 0), ([12], 0), ([0.1*r1mach(([3], 0))], 0))
        XNUSML_[0] = sqrt(r1mach(([3], 0))/8.0)
        XSML_[0] = 0.1*r1mach(([3], 0))
        ALNSML_[0] = log(r1mach(([1], 0)))
        ALNBIG_[0] = log(r1mach(([2], 0)))
        ALNEPS_[0] = log(0.1*r1mach(([3], 0)))
    FIRST_[0] = False
    if XNU < 0.0 or XNU >= 1.0:
        xermsg((['SLATEC'], 0), (['R9KNUS'], 0), (['XNU MUST BE GE 0 AND LT 1'], 0), ([1], 0), ([2], 0))
    if X <= 0.0:
        xermsg((['SLATEC'], 0), (['R9KNUS'], 0), (['X MUST BE GT 0'], 0), ([2], 0), ([2], 0))
    ISWTCH_[oISWTCH] = 0
    if not X > 2.0:
        V = XNU
        if XNU > 0.5:
            V = 1.0 - XNU
        ALNZ = 2.0*(log(X) - ALN2)
        if not X > XNU:
            if -(0.5*XNU*ALNZ) - ALN2 - log(XNU) > ALNBIG_[0]:
                xermsg((['SLATEC'], 0), (['R9KNUS'], 0), (['X SO SMALL BESSEL K-SUB-XNU OVERFLOWS'], 0), ([3], 0), ([2], 0))
        VLNZ = V*ALNZ
        X2TOV = exp(0.5*VLNZ)
        ZTOV = 0.0
        if VLNZ > ALNSML_[0]:
            ZTOV = X2TOV*X2TOV
        A0 = 0.5*gamma(([1.0 + V], 0))
        B0 = 0.5*gamma(([1.0 - V], 0))
        C0 = -EULER
        if ZTOV > 0.5 and V > XNUSML_[0]:
            C0 = -0.75 + csevl(([8.0*V*V - 1.0], 0), (C0KCS, 0), (NTC0K_, 0))
        if ZTOV <= 0.5:
            ALPHA[0] = (A0 - ZTOV*B0)/V
        if ZTOV > 0.5:
            ALPHA[0] = C0 - ALNZ*(0.75 + csevl(([VLNZ/0.35 + 1.0], 0), (ZNU1CS, 0), (NTZNU1_, 0)))*B0
        BETA[0] = -(0.5*(A0 + ZTOV*B0))
        Z = 0.0
        if X > XSML_[0]:
            Z = 0.25*X*X
        NTERMS = int(max(2.0, 11.0 + (8.0*ALNZ - 25.19 - ALNEPS_[0])/(4.28 - ALNZ)))
        _r1 = range(2, NTERMS + 1)
        for I in _r1:
            XI = float(I - 1)
            A0 = A0/(XI*(XI - V))
            B0 = B0/(XI*(XI + V))
            ALPHA[I-1] = (ALPHA[I-2] + 2.0*XI*A0)/(XI*(XI + V))
            BETA[I-1] = (XI - 0.5*V)*ALPHA[I-1] - ZTOV*B0
        else: I = _r1.start + len(_r1)*_r1.step
        BKNU_[oBKNU] = ALPHA[NTERMS-1]
        BKNUD = BETA[NTERMS-1]
        for II in range(2, NTERMS + 1):
            I = NTERMS + 1 - II
            BKNU_[oBKNU] = ALPHA[I-1] + BKNU_[oBKNU]*Z
            BKNUD = BETA[I-1] + BKNUD*Z
        EXPX = exp(X)
        BKNU_[oBKNU] = EXPX*BKNU_[oBKNU]/X2TOV
        if -(0.5*(XNU + 1.0)*ALNZ) - 2.0*ALN2 > ALNBIG_[0]:
            ISWTCH_[oISWTCH] = 1
        if ISWTCH_[oISWTCH] == 1:
            return
        BKNUD = EXPX*BKNUD*2.0/(X2TOV*X)
        if XNU <= 0.5:
            BKNU1_[oBKNU1] = V*BKNU_[oBKNU]/X - BKNUD
        if XNU <= 0.5:
            return
        BKNU0 = BKNU_[oBKNU]
        BKNU_[oBKNU] = -(V*BKNU_[oBKNU]/X) - BKNUD
        BKNU1_[oBKNU1] = 2.0*XNU*BKNU_[oBKNU]/X + BKNU0
        return
    SQRTX = sqrt(X)
    if X > 1.0/XSML_[0]:
        BKNU_[oBKNU] = SQPI2/SQRTX
        BKNU1_[oBKNU1] = BKNU_[oBKNU]
        return
    AN = -1.56 + 4.0/X
    BN = -0.29 - 0.22/X
    NTERMS = min(15, int(max(3.0, AN + BN*ALNEPS_[0])))
    for INU in range(1, 3):
        XMU = 0.0
        if INU == 1 and XNU > XNUSML_[0]:
            XMU = 4.0*XNU*XNU
        if INU == 2:
            XMU = 4.0*(abs(XNU) + 1.0)**2
        A[0] = 1.0 - XMU
        A[1] = 9.0 - XMU
        A[2] = 25.0 - XMU
        if A[1] == 0.0:
            RESULT = SQPI2*(16.0*X + XMU + 7.0)/(16.0*X*SQRTX)
        if A[1] != 0.0:
            ALPHA[0] = 1.0
            ALPHA[1] = (16.0*X + A[1])/A[1]
            ALPHA[2] = ((768.0*X + 48.0*A[2])*X + A[1]*A[2])/(A[1]*A[2])
            BETA[0] = 1.0
            BETA[1] = (16.0*X + (XMU + 7.0))/A[1]
            BETA[2] = ((768.0*X + 48.0*(XMU + 23.0))*X + ((XMU + 62.0)*XMU + 129.0))/(A[1]*A[2])
            if not NTERMS < 4:
                _r2 = range(4, NTERMS + 1)
                for I in _r2:
                    N = I - 1
                    X2N = float(2*N - 1)
                    A[I-1] = (X2N + 2.0)**2 - XMU
                    QQ = 16.0*X2N/A[I-1]
                    P1 = -(X2N*(12*N*N - 20*N - A[0])/((X2N - 2.0)*A[I-1])) - QQ*X
                    P2 = (12*N*N - 28*N + 8 - A[0])/A[I-1] - QQ*X
                    P3 = -(X2N*A[I-4]/((X2N - 2.0)*A[I-1]))
                    ALPHA[I-1] = -(P1*ALPHA[I-2]) - P2*ALPHA[I-3] - P3*ALPHA[I-4]
                    BETA[I-1] = -(P1*BETA[I-2]) - P2*BETA[I-3] - P3*BETA[I-4]
                else: I = _r2.start + len(_r2)*_r2.step
            RESULT = SQPI2*BETA[NTERMS-1]/(SQRTX*ALPHA[NTERMS-1])
        if INU == 1:
            BKNU_[oBKNU] = RESULT
        if INU == 2:
            BKNU1_[oBKNU1] = RESULT
    return
