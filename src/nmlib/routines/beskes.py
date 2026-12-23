from .._rt import _sign, log
from .r1mach import r1mach
from .r9knus import r9knus
from .xermsg import xermsg

ALNBIG_ = [0.0]

def beskes(_XNU, _X, _NIN, _BKE):
    """Compute a sequence of exponentially scaled modified Bessel functions of the third kind of fractional order."""
    XNU = _XNU[0][_XNU[1]]
    X = _X[0][_X[1]]
    NIN = _NIN[0][_NIN[1]]
    BKNU1_ = [0.0]
    ISWTCH_ = [0]
    V = VINCR = DIRECT = VEND = 0.0
    N = I = 0
    BKE_, oBKE_ = _BKE
    oBKE = oBKE_ - 1
    if ALNBIG_[0] == 0.0:
        ALNBIG_[0] = log(r1mach(([2], 0)))
    V = abs(XNU)
    N = abs(NIN)
    if V >= 1.0:
        xermsg((['SLATEC'], 0), (['BESKES'], 0), (['ABS(XNU) MUST BE LT 1'], 0), ([2], 0), ([2], 0))
    if X <= 0.0:
        xermsg((['SLATEC'], 0), (['BESKES'], 0), (['X IS LE 0'], 0), ([3], 0), ([2], 0))
    if N == 0:
        xermsg((['SLATEC'], 0), (['BESKES'], 0), (['N THE NUMBER IN THE SEQUENCE IS 0'], 0), ([4], 0), ([2], 0))
    r9knus(([V], 0), _X, (BKE_, oBKE+1), (BKNU1_, 0), (ISWTCH_, 0))
    if N == 1:
        return
    VINCR = _sign(1.0, float(NIN))
    DIRECT = VINCR
    if XNU != 0.0:
        DIRECT = VINCR*_sign(1.0, XNU)
    if ISWTCH_[0] == 1 and DIRECT > 0.0:
        xermsg((['SLATEC'], 0), (['BESKES'], 0), (['X SO SMALL BESSEL K-SUB-XNU+1 OVERFLOWS'], 0), ([5], 0), ([2], 0))
    BKE_[oBKE+2] = BKNU1_[0]
    if DIRECT < 0.0:
        r9knus(([abs(XNU + VINCR)], 0), _X, (BKE_, oBKE+2), (BKNU1_, 0), (ISWTCH_, 0))
    if N == 2:
        return
    VEND = abs(XNU + NIN) - 1.0
    if (VEND - 0.5)*log(VEND) + 0.27 - VEND*(log(X) - 0.694) > ALNBIG_[0]:
        xermsg((['SLATEC'], 0), (['BESKES'], 0), (['X SO SMALL OR ABS(NU) SO BIG THAT BESSEL K-SUB-NU OVERFLOWS'], 0), ([5], 0), ([2], 0))
    V = XNU
    for I in range(3, N + 1):
        V = V + VINCR
        BKE_[oBKE+I] = 2.0*V*BKE_[oBKE+I-1]/X + BKE_[oBKE+I-2]
    return
