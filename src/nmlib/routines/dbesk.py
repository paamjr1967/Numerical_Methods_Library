from .._rt import log, sqrt
from .d1mach import d1mach
from .dasyik import dasyik
from .dbesk0 import dbesk0
from .dbesk1 import dbesk1
from .dbsk0e import dbsk0e
from .dbsk1e import dbsk1e
from .dbsknu import dbsknu
from .i1mach import i1mach
from .xermsg import xermsg

NULIM = [35, 70]

def dbesk(_X, _FNU, _KODE, _N, _Y, _NZ):
    """Implement forward recursion on the three term recursion relation for a sequence of non-negative order Bessel functions K/SUB(FNU+I-1)/(X), or scaled Bessel functions EXP(X)*K/SUB(FNU+I-1)/(X), I=1,...,N for real, positive X and non-negative orders FNU."""
    X = _X[0][_X[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    MZ_ = [0]
    CN_ = [0.0]
    RTZ_ = [0.0]
    I = J = K = NB = ND = NN = NUD = 0
    DNU = ELIM = ETX = FLGIK = FN = FNN = GLN = GNU = S = S1 = S2 = T = 0.0
    TM = TRX = XLIM = ZN = 0.0
    Y_, oY_ = _Y
    oY = oY_ - 1
    W = [0.0, 0.0]
    _p1 = 0
    while True:
        if _p1 == 0:
            NN = -i1mach(([15], 0))
            ELIM = 2.303*(NN*d1mach(([5], 0)) - 3.0)
            XLIM = d1mach(([1], 0))*1000.0
            if KODE < 1 or KODE > 2:
                xermsg((['SLATEC'], 0), (['DBESK'], 0), (['SCALING OPTION, KODE, NOT 1 OR 2'], 0), ([2], 0), ([1], 0))
                return
            if FNU < 0.0:
                xermsg((['SLATEC'], 0), (['DBESK'], 0), (['ORDER, FNU, LESS THAN ZERO'], 0), ([2], 0), ([1], 0))
                return
            if X <= 0.0:
                xermsg((['SLATEC'], 0), (['DBESK'], 0), (['X LESS THAN OR EQUAL TO ZERO'], 0), ([2], 0), ([1], 0))
                return
            if X < XLIM:
                xermsg((['SLATEC'], 0), (['DBESK'], 0), (['OVERFLOW, FNU OR N TOO LARGE OR X TOO SMALL'], 0), ([6], 0), ([1], 0))
                return
            if N < 1:
                xermsg((['SLATEC'], 0), (['DBESK'], 0), (['N LESS THAN ONE'], 0), ([2], 0), ([1], 0))
                return
            ETX = float(KODE - 1)
            ND = N
            NZ_[oNZ] = 0
            NUD = int(FNU)
            DNU = FNU - NUD
            GNU = FNU
            NN = min(2, ND)
            FN = FNU + N - 1
            FNN = FN
            if FN < 2.0:
                _p1 = 150
                continue
            ZN = X/FN
            if ZN == 0.0:
                xermsg((['SLATEC'], 0), (['DBESK'], 0), (['OVERFLOW, FNU OR N TOO LARGE OR X TOO SMALL'], 0), ([6], 0), ([1], 0))
                return
            RTZ_[0] = sqrt(1.0 + ZN*ZN)
            GLN = log((1.0 + RTZ_[0])/ZN)
            T = RTZ_[0]*(1.0 - ETX) + ETX/(ZN + RTZ_[0])
            CN_[0] = -(FN*(T - GLN))
            if CN_[0] > ELIM:
                xermsg((['SLATEC'], 0), (['DBESK'], 0), (['OVERFLOW, FNU OR N TOO LARGE OR X TOO SMALL'], 0), ([6], 0), ([1], 0))
                return
            if NUD < NULIM[NN-1]:
                _p1 = 30
                continue
            if NN == 1:
                _p1 = 20
                continue
            _p1 = 10
        if _p1 == 10:
            FN = GNU
            ZN = X/FN
            RTZ_[0] = sqrt(1.0 + ZN*ZN)
            GLN = log((1.0 + RTZ_[0])/ZN)
            T = RTZ_[0]*(1.0 - ETX) + ETX/(ZN + RTZ_[0])
            CN_[0] = -(FN*(T - GLN))
            _p1 = 20
        if _p1 == 20:
            if CN_[0] < -ELIM:
                _p1 = 230
                continue
            FLGIK = -1.0
            dasyik(_X, ([GNU], 0), _KODE, ([FLGIK], 0), (RTZ_, 0), (CN_, 0), ([NN], 0), _Y)
            if NN == 1:
                _p1 = 240
                continue
            TRX = 2.0/X
            TM = (GNU + GNU + 2.0)/X
            _p1 = 130
            continue
        if _p1 == 30:
            if KODE != 2:
                if X > ELIM:
                    _p1 = 230
                    continue
            if DNU == 0.0:
                if KODE != 2:
                    S1 = dbesk0(_X)
                else:
                    S1 = dbsk0e(_X)
                if NUD == 0 and ND == 1:
                    _p1 = 120
                    continue
                if KODE != 2:
                    S2 = dbesk1(_X)
                    _p1 = 90
                    continue
                S2 = dbsk1e(_X)
            else:
                NB = 2
                if NUD == 0 and ND == 1:
                    NB = 1
                dbsknu(_X, ([DNU], 0), _KODE, ([NB], 0), (W, 0), _NZ)
                S1 = W[0]
                if NB == 1:
                    _p1 = 120
                    continue
                S2 = W[1]
            _p1 = 90
        if _p1 == 90:
            TRX = 2.0/X
            TM = (DNU + DNU + 2.0)/X
            if ND == 1:
                NUD = NUD - 1
            if not NUD > 0:
                if ND > 1:
                    _p1 = 120
                    continue
                S1 = S2
            else:
                for I in range(1, NUD + 1):
                    S = S2
                    S2 = TM*S2 + S1
                    S1 = S
                    TM = TM + TRX
                if ND == 1:
                    S1 = S2
            _p1 = 120
        if _p1 == 120:
            Y_[oY+1] = S1
            if ND == 1:
                _p1 = 240
                continue
            Y_[oY+2] = S2
            _p1 = 130
        if _p1 == 130:
            if ND == 2:
                _p1 = 240
                continue
            for I in range(3, ND + 1):
                Y_[oY+I] = TM*Y_[oY+I-1] + Y_[oY+I-2]
                TM = TM + TRX
            _p1 = 240
            continue
        if _p1 == 150:
            if KODE != 2:
                if X > ELIM:
                    _p1 = 230
                    continue
            if not FN <= 1.0:
                if -(FN*(log(X) - 0.693)) > ELIM:
                    xermsg((['SLATEC'], 0), (['DBESK'], 0), (['OVERFLOW, FNU OR N TOO LARGE OR X TOO SMALL'], 0), ([6], 0), ([1], 0))
                    return
            if DNU != 0.0:
                dbsknu(_X, _FNU, _KODE, ([ND], 0), _Y, (MZ_, 0))
                _p1 = 240
                continue
            J = NUD
            if J != 1:
                J = J + 1
                if KODE != 2:
                    Y_[oY+J] = dbesk0(_X)
                else:
                    Y_[oY+J] = dbsk0e(_X)
                if ND == 1:
                    _p1 = 240
                    continue
                J = J + 1
            if KODE != 2:
                Y_[oY+J] = dbesk1(_X)
                _p1 = 240
                continue
            Y_[oY+J] = dbsk1e(_X)
            _p1 = 240
            continue
        if _p1 == 230:
            NUD = NUD + 1
            ND = ND - 1
            if ND != 0:
                NN = min(2, ND)
                GNU = GNU + 1.0
                if FNN < 2.0:
                    _p1 = 230
                    continue
                if NUD < NULIM[NN-1]:
                    _p1 = 230
                    continue
                _p1 = 10
                continue
            _p1 = 240
        if _p1 == 240:
            NZ_[oNZ] = N - ND
            if NZ_[oNZ] == 0:
                return
            if ND != 0:
                for I in range(1, ND + 1):
                    J = N - I + 1
                    K = ND - I + 1
                    Y_[oY+J] = Y_[oY+K]
            for I in range(1, NZ_[oNZ] + 1):
                Y_[oY+I] = 0.0
            return
        break
