from .._rt import log, sqrt
from .d1mach import d1mach
from .dasyjy import dasyjy
from .dbesy0 import dbesy0
from .dbesy1 import dbesy1
from .dbsynu import dbsynu
from .dyairy import dyairy
from .i1mach import i1mach
from .xermsg import xermsg

NULIM = [70, 100]

def dbesy(_X, _FNU, _N, _Y):
    """Implement forward recursion on the three term recursion relation for a sequence of non-negative order Bessel functions Y/SUB(FNU+I-1)/(X), I=1,...,N for real, positive X and non-negative orders FNU."""
    X = _X[0][_X[1]]
    FNU = _FNU[0][_FNU[1]]
    N = _N[0][_N[1]]
    IFLW_ = [0]
    I = J = NB = ND = NN = NUD = 0
    AZN = CN = DNU = ELIM = FLGJY = FN = RAN = S = S1 = S2 = TM = TRX = 0.0
    W2N = XLIM = XXN = 0.0
    Y_, oY_ = _Y
    oY = oY_ - 1
    W = [0.0, 0.0]
    WK = [0.0]*7
    _p1 = 0
    while True:
        if _p1 == 0:
            NN = -i1mach(([15], 0))
            ELIM = 2.303*(NN*d1mach(([5], 0)) - 3.0)
            XLIM = d1mach(([1], 0))*1000.0
            if FNU < 0.0:
                xermsg((['SLATEC'], 0), (['DBESY'], 0), (['ORDER, FNU, LESS THAN ZERO'], 0), ([2], 0), ([1], 0))
                return
            if X <= 0.0:
                xermsg((['SLATEC'], 0), (['DBESY'], 0), (['X LESS THAN OR EQUAL TO ZERO'], 0), ([2], 0), ([1], 0))
                return
            if X < XLIM:
                xermsg((['SLATEC'], 0), (['DBESY'], 0), (['OVERFLOW, FNU OR N TOO LARGE OR X TOO SMALL'], 0), ([6], 0), ([1], 0))
                return
            if N < 1:
                xermsg((['SLATEC'], 0), (['DBESY'], 0), (['N LESS THAN ONE'], 0), ([2], 0), ([1], 0))
                return
            ND = N
            NUD = int(FNU)
            DNU = FNU - NUD
            NN = min(2, ND)
            FN = FNU + N - 1
            if FN < 2.0:
                _p1 = 100
                continue
            XXN = X/FN
            W2N = 1.0 - XXN*XXN
            if not W2N <= 0.0:
                RAN = sqrt(W2N)
                AZN = log((1.0 + RAN)/XXN) - RAN
                CN = FN*AZN
                if CN > ELIM:
                    xermsg((['SLATEC'], 0), (['DBESY'], 0), (['OVERFLOW, FNU OR N TOO LARGE OR X TOO SMALL'], 0), ([6], 0), ([1], 0))
                    return
            if not NUD < NULIM[NN-1]:
                FLGJY = -1.0
                dasyjy(dyairy, _X, _FNU, ([FLGJY], 0), ([NN], 0), _Y, (WK, 0), (IFLW_, 0))
                if IFLW_[0] != 0:
                    xermsg((['SLATEC'], 0), (['DBESY'], 0), (['OVERFLOW, FNU OR N TOO LARGE OR X TOO SMALL'], 0), ([6], 0), ([1], 0))
                    return
                if NN == 1:
                    return
                TRX = 2.0/X
                TM = (FNU + FNU + 2.0)/X
            else:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        if DNU == 0.0:
                            S1 = dbesy0(_X)
                            if NUD == 0 and ND == 1:
                                _p2 = 70
                                continue
                            S2 = dbesy1(_X)
                        else:
                            NB = 2
                            if NUD == 0 and ND == 1:
                                NB = 1
                            dbsynu(_X, ([DNU], 0), ([NB], 0), (W, 0))
                            S1 = W[0]
                            if NB == 1:
                                _p2 = 70
                                continue
                            S2 = W[1]
                        TRX = 2.0/X
                        TM = (DNU + DNU + 2.0)/X
                        if ND == 1:
                            NUD = NUD - 1
                        if not NUD > 0:
                            if ND > 1:
                                _p2 = 70
                                continue
                            S1 = S2
                        else:
                            for I in range(1, NUD + 1):
                                S = S2
                                S2 = TM*S2 - S1
                                S1 = S
                                TM = TM + TRX
                            if ND == 1:
                                S1 = S2
                        _p2 = 70
                    if _p2 == 70:
                        Y_[oY+1] = S1
                        if ND == 1:
                            return
                        Y_[oY+2] = S2
                    break
            _p1 = 80
        if _p1 == 80:
            if ND == 2:
                return
            for I in range(3, ND + 1):
                Y_[oY+I] = TM*Y_[oY+I-1] - Y_[oY+I-2]
                TM = TM + TRX
            return
        if _p1 == 100:
            if not FN <= 1.0:
                if -(FN*(log(X) - 0.693)) > ELIM:
                    xermsg((['SLATEC'], 0), (['DBESY'], 0), (['OVERFLOW, FNU OR N TOO LARGE OR X TOO SMALL'], 0), ([6], 0), ([1], 0))
                    return
            if DNU != 0.0:
                dbsynu(_X, _FNU, ([ND], 0), _Y)
                return
            J = NUD
            if J != 1:
                J = J + 1
                Y_[oY+J] = dbesy0(_X)
                if ND == 1:
                    return
                J = J + 1
            Y_[oY+J] = dbesy1(_X)
            if ND == 1:
                return
            TRX = 2.0/X
            TM = TRX
            _p1 = 80
            continue
        break
