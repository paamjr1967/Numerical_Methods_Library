from .._rt import sqrt
from .d1mach import d1mach
from .i1mach import i1mach

GR = [1.0, -0.015625, 0.0025634765625, -0.0012798309326171875, 0.0013435110449790955, -0.0024328966392204165, 
    0.006754237533641572, -0.02663696061311782, 0.14152745551956433, -0.9743845430322016, 8.436862512297838, 
    -89.72583216405525]

def dgamrn(_X):
    """Subsidiary to DBSKIN"""
    DGAMRN = 0.0
    X = _X[0][_X[1]]
    I1M11 = K = MX = NX = 0
    FLN = RLN = S = TOL = TRM = XDMY = XINC = XM = XMIN = XP = XSQ = 0.0
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            NX = int(X)
            TOL = max(d1mach(([4], 0)), 1e-18)
            I1M11 = i1mach(([14], 0))
            RLN = d1mach(([5], 0))*I1M11
            FLN = min(RLN, 20.0)
            FLN = max(FLN, 3.0)
            FLN = FLN - 3.0
            XM = 2.0 + FLN*(0.2366 + 0.01723*FLN)
            MX = int(XM) + 1
            XMIN = float(MX)
            XDMY = X - 0.25
            XINC = 0.0
            if not X >= XMIN:
                XINC = XMIN - NX
                XDMY = XDMY + XINC
            S = 1.0
            if not XDMY*TOL > 1.0:
                XSQ = 1.0/(XDMY*XDMY)
                XP = XSQ
                for K in range(2, 13):
                    TRM = GR[K-1]*XP
                    if abs(TRM) < TOL:
                        _p1 = 30
                        _j = 30
                        break
                    S = S + TRM
                    XP = XP*XSQ
                if _j:
                    _j = 0; continue
            _p1 = 30
        if _p1 == 30:
            S = S/sqrt(XDMY)
            if XINC != 0.0:
                NX = int(XINC)
                XP = 0.0
                for I in range(1, NX + 1):
                    S = S*(1.0 + 0.5/(X + XP))
                    XP = XP + 1.0
                DGAMRN = S
                return DGAMRN
            DGAMRN = S
            return DGAMRN
        break
    return DGAMRN
