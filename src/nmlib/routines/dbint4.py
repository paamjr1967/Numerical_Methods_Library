from .._rt import _imod, sqrt
from .d1mach import d1mach
from .dbnfac import dbnfac
from .dbnslv import dbnslv
from .dbspvd import dbspvd
from .xermsg import xermsg

def dbint4(_X, _Y, _NDATA, _IBCL, _IBCR, _FBCL, _FBCR, _KNTOPT, _T, _BCOEF, _N, _K, _W):
    """Compute the B-representation of a cubic spline which interpolates given data."""
    NDATA = _NDATA[0][_NDATA[1]]
    IBCL = _IBCL[0][_IBCL[1]]
    IBCR = _IBCR[0][_IBCR[1]]
    FBCL = _FBCL[0][_FBCL[1]]
    FBCR = _FBCR[0][_FBCR[1]]
    KNTOPT = _KNTOPT[0][_KNTOPT[1]]
    N_, oN = _N
    K_, oK = _K
    IFLAG_ = [0]
    I = ILB = ILEFT = IT = IUB = IW = IWP = J = JW = NDM = NP = NWROW = 0
    TOL = TXN = TX1 = WDTOL = XL = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    T_, oT_ = _T
    oT = oT_ - 1
    BCOEF_, oBCOEF_ = _BCOEF
    oBCOEF = oBCOEF_ - 1
    W_, oW_ = _W
    oW = oW_ - 6
    VNIKX = [0.0]*16
    WORK = [0.0]*15
    _p1 = 0
    while True:
        if _p1 == 0:
            WDTOL = d1mach(([4], 0))
            TOL = sqrt(WDTOL)
            if NDATA < 2:
                xermsg((['SLATEC'], 0), (['DBINT4'], 0), (['NDATA IS LESS THAN 2'], 0), ([2], 0), ([1], 0))
                return
            NDM = NDATA - 1
            for I in range(1, NDM + 1):
                if X_[oX+I] >= X_[oX+I+1]:
                    xermsg((['SLATEC'], 0), (['DBINT4'], 0), (['X VALUES ARE NOT DISTINCT OR NOT ORDERED'], 0), ([2], 0), ([1], 0))
                    return
            if IBCL < 1 or IBCL > 2:
                xermsg((['SLATEC'], 0), (['DBINT4'], 0), (['IBCL IS NOT 1 OR 2'], 0), ([2], 0), ([1], 0))
                return
            if IBCR < 1 or IBCR > 2:
                xermsg((['SLATEC'], 0), (['DBINT4'], 0), (['IBCR IS NOT 1 OR 2'], 0), ([2], 0), ([1], 0))
                return
            if KNTOPT < 1 or KNTOPT > 3:
                xermsg((['SLATEC'], 0), (['DBINT4'], 0), (['KNTOPT IS NOT 1, 2, OR 3'], 0), ([2], 0), ([1], 0))
                return
            K_[oK] = 4
            N_[oN] = NDATA + 2
            NP = N_[oN] + 1
            for I in range(1, NDATA + 1):
                T_[oT+I+3] = X_[oX+I]
            _t2 = KNTOPT
            if _t2 == 1:
                _p1 = 30
                continue
            if _t2 == 2:
                _p1 = 50
                continue
            if _t2 == 3:
                _p1 = 90
                continue
            _p1 = 30
        if _p1 == 30:
            for I in range(1, 4):
                T_[oT+4 - I] = X_[oX+1]
                T_[oT+NP + I] = X_[oX+NDATA]
            _p1 = 110
            continue
        if _p1 == 50:
            if not NDATA > 3:
                XL = (X_[oX+NDATA] - X_[oX+1])/3.0
                for I in range(1, 4):
                    T_[oT+4 - I] = T_[oT+5 - I] - XL
                    T_[oT+NP + I] = T_[oT+NP + I-1] + XL
                _p1 = 110
                continue
            TX1 = X_[oX+1] + X_[oX+1]
            TXN = X_[oX+NDATA] + X_[oX+NDATA]
            for I in range(1, 4):
                T_[oT+4 - I] = TX1 - X_[oX+I+1]
                T_[oT+NP + I] = TXN - X_[oX+NDATA - I]
            _p1 = 110
            continue
        if _p1 == 90:
            for I in range(1, 4):
                T_[oT+4 - I] = W_[oW+4 - I+5]
                JW = max(1, I - 1)
                IW = _imod(I + 2, 5) + 1
                T_[oT+NP + I] = W_[oW+IW+JW*5]
                if T_[oT+4 - I] > T_[oT+5 - I]:
                    xermsg((['SLATEC'], 0), (['DBINT4'], 0), (['KNOT INPUT THROUGH W ARRAY IS NOT ORDERED PROPERLY'], 0), ([2], 0), ([1], 0))
                    return
                if T_[oT+NP + I] < T_[oT+NP + I-1]:
                    xermsg((['SLATEC'], 0), (['DBINT4'], 0), (['KNOT INPUT THROUGH W ARRAY IS NOT ORDERED PROPERLY'], 0), ([2], 0), ([1], 0))
                    return
            _p1 = 110
        if _p1 == 110:
            for I in range(1, 6):
                for J in range(1, N_[oN] + 1):
                    W_[oW+I+J*5] = 0.0
            IT = IBCL + 1
            dbspvd(_T, _K, ([IT], 0), (X_, oX+1), _K, ([4], 0), (VNIKX, 0), (WORK, 0))
            IW = 0
            if abs(VNIKX[2]) < TOL:
                IW = 1
            for J in range(1, 4):
                W_[oW+J+(4 - J)*5+1] = VNIKX[4 - J+IT*4-5]
                W_[oW+J+(4 - J)*5] = VNIKX[4 - J-1]
            BCOEF_[oBCOEF+1] = Y_[oY+1]
            BCOEF_[oBCOEF+2] = FBCL
            ILEFT = 4
            if not NDM < 2:
                for I in range(2, NDM + 1):
                    ILEFT = ILEFT + 1
                    dbspvd(_T, _K, ([1], 0), (X_, oX+I), ([ILEFT], 0), ([4], 0), (VNIKX, 0), (WORK, 0))
                    for J in range(1, 4):
                        W_[oW+J+(3 + I - J)*5+1] = VNIKX[4 - J-1]
                    BCOEF_[oBCOEF+I+1] = Y_[oY+I]
            IT = IBCR + 1
            dbspvd(_T, _K, ([IT], 0), (X_, oX+NDATA), ([ILEFT], 0), ([4], 0), (VNIKX, 0), (WORK, 0))
            JW = 0
            if abs(VNIKX[1]) < TOL:
                JW = 1
            for J in range(1, 4):
                W_[oW+J+(3 + NDATA - J)*5+1] = VNIKX[5 - J+IT*4-5]
                W_[oW+J+(3 + NDATA - J)*5+2] = VNIKX[5 - J-1]
            BCOEF_[oBCOEF+N_[oN]-1] = FBCR
            BCOEF_[oBCOEF+N_[oN]] = Y_[oY+NDATA]
            ILB = 2 - JW
            IUB = 2 - IW
            NWROW = 5
            IWP = IW + 1
            dbnfac((W_, oW+IWP+5), ([NWROW], 0), _N, ([ILB], 0), ([IUB], 0), (IFLAG_, 0))
            if IFLAG_[0] == 2:
                xermsg((['SLATEC'], 0), (['DBINT4'], 0), (['THE SYSTEM OF EQUATIONS IS SINGULAR'], 0), ([2], 0), ([1], 0))
                return
            dbnslv((W_, oW+IWP+5), ([NWROW], 0), _N, ([ILB], 0), ([IUB], 0), _BCOEF)
            return
        break
