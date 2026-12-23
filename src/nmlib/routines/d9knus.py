from .._rt import exp, log, sqrt
from .d1mach import d1mach
from .dcsevl import dcsevl
from .dgamma import dgamma
from .initds import initds
from .xermsg import xermsg

ALN2 = 0.6931471805599453
EULER = 0.5772156649015329
SQPI2 = 1.2533141373155003
XNUSML_ = [0.0]
XSML_ = [0.0]
ALNSML_ = [0.0]
ALNBIG_ = [0.0]
ALNEPS_ = [0.0]
FIRST_ = [True]
NTC0K_ = [0]
NTZNU1_ = [0]
C0KCS = [0.06018305724262611, -0.15364871433017285, -0.011751176008210492, -0.0008524878889197951, 
    -6.132983876749679e-05, -4.405228124551045e-06, -3.163124672838449e-07, -2.271071938289959e-08, 
    -1.630564460807761e-09, -1.1706939299414777e-10, -8.405206378646444e-12, -6.034667011897999e-13, 
    -4.332696033568137e-14, -3.1107358030203544e-15, -2.233407822673698e-16, -1.6035146716864228e-17, 
    -1.1512717363666556e-18, -8.265759174683695e-20, -5.934548080638395e-21, -4.260813819646714e-22, 
    -3.0591266864812876e-23, -2.1963541426734577e-24, -1.5769113261495835e-25, -1.1321713935950322e-26, 
    -8.128624883459841e-28, -5.836090089345322e-29, -4.1901241623610924e-30, -3.0083737960206433e-31, 
    -2.1599152067808648e-32]
ZNU1CS = [0.20330675699419173, 0.14007793341321978, 0.007916796961001614, 0.00033980118253210405, 
    1.1741975688989337e-05, 3.393575706122617e-07, 8.4259417697622e-09, 1.8333667702485008e-10, 
    3.549698447044163e-12, 6.190324964698874e-14, 9.819645356804393e-16, 1.4285131439649047e-17, 
    1.9189492188782529e-19, 2.3943097973949892e-21, 2.7889024681534736e-23, 3.0460665063303345e-25, 
    3.1317323704219182e-27, 3.0413309898785495e-29, 2.798403846368331e-31, 2.446371862744976e-33]

def d9knus(_XNU, _X, _BKNU, _BKNU1, _ISWTCH):
    """Compute Bessel functions EXP(X)*K-SUB-XNU(X) and EXP(X)* K-SUB-XNU+1(X) for 0.0 .LE. XNU .LT. 1.0."""
    XNU = _XNU[0][_XNU[1]]
    X = _X[0][_X[1]]
    BKNU_, oBKNU = _BKNU
    BKNU1_, oBKNU1 = _BKNU1
    ISWTCH_, oISWTCH = _ISWTCH
    ALNZ = A0 = BKNUD = BKNU0 = B0 = C0 = EXPX = P1 = P2 = P3 = QQ = RESULT = 0.0
    SQRTX = V = VLNZ = XI = XMU = X2N = X2TOV = Z = ZTOV = ETA = AN = BN = 0.0
    NTERMS = I = II = INU = N = 0
    ALPHA = [0.0]*32
    BETA = [0.0]*32
    A = [0.0]*32
    if FIRST_[0]:
        ETA = 0.1*d1mach(([3], 0))
        NTC0K_[0] = initds((C0KCS, 0), ([29], 0), ([ETA], 0))
        NTZNU1_[0] = initds((ZNU1CS, 0), ([20], 0), ([ETA], 0))
        XNUSML_[0] = sqrt(d1mach(([3], 0))/8.0)
        XSML_[0] = 0.1*d1mach(([3], 0))
        ALNSML_[0] = log(d1mach(([1], 0)))
        ALNBIG_[0] = log(d1mach(([2], 0)))
        ALNEPS_[0] = log(0.1*d1mach(([3], 0)))
    FIRST_[0] = False
    if XNU < 0.0 or XNU >= 1.0:
        xermsg((['SLATEC'], 0), (['D9KNUS'], 0), (['XNU MUST BE GE 0 AND LT 1'], 0), ([1], 0), ([2], 0))
    if X <= 0.0:
        xermsg((['SLATEC'], 0), (['D9KNUS'], 0), (['X MUST BE GT 0'], 0), ([2], 0), ([2], 0))
    ISWTCH_[oISWTCH] = 0
    if not X > 2.0:
        V = XNU
        if XNU > 0.5:
            V = 1.0 - XNU
        ALNZ = 2.0*(log(X) - ALN2)
        if not X > XNU:
            if -(0.5*XNU*ALNZ) - ALN2 - log(XNU) > ALNBIG_[0]:
                xermsg((['SLATEC'], 0), (['D9KNUS'], 0), (['X SO SMALL BESSEL K-SUB-XNU OVERFLOWS'], 0), ([3], 0), ([2], 0))
        VLNZ = V*ALNZ
        X2TOV = exp(0.5*VLNZ)
        ZTOV = 0.0
        if VLNZ > ALNSML_[0]:
            ZTOV = X2TOV*X2TOV
        A0 = 0.5*dgamma(([1.0 + V], 0))
        B0 = 0.5*dgamma(([1.0 - V], 0))
        C0 = -EULER
        if ZTOV > 0.5 and V > XNUSML_[0]:
            C0 = -0.75 + dcsevl(([8.0*V*V - 1.0], 0), (C0KCS, 0), (NTC0K_, 0))
        if ZTOV <= 0.5:
            ALPHA[0] = (A0 - ZTOV*B0)/V
        if ZTOV > 0.5:
            ALPHA[0] = C0 - ALNZ*(0.75 + dcsevl(([VLNZ/0.35 + 1.0], 0), (ZNU1CS, 0), (NTZNU1_, 0)))*B0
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
    AN = -0.6 - 1.02/X
    BN = -0.27 - 0.53/X
    NTERMS = min(32, int(max(3.0, AN + BN*ALNEPS_[0])))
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
