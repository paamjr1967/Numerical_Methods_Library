from .._rt import _common
from .blktr1 import blktr1
from .compb import compb
from .cprod import cprod
from .cprodp import cprodp
from .prod import prod
from .prodp import prodp

C_CBLKT = _common('CBLKT', 7)

def blktri(_IFLG, _NP, _N, _AN, _BN, _CN, _MP, _M, _AM, _BM, _CM, _IDIMY, _Y, _IERROR, _W):
    """Solve a block tridiagonal system of linear equations (usually resulting from the discretization of separable two-dimensional elliptic equations)."""
    IFLG = _IFLG[0][_IFLG[1]]
    NP = _NP[0][_NP[1]]
    N = _N[0][_N[1]]
    MP = _MP[0][_MP[1]]
    M_, oM = _M
    IDIMY = _IDIMY[0][_IDIMY[1]]
    IERROR_, oIERROR = _IERROR
    NH = NL = IWAH = IW1 = IWBH = IW2 = IW3 = IWD = IWW = IWU = 0
    AN_, oAN_ = _AN
    oAN = oAN_ - 1
    BN_, oBN_ = _BN
    oBN = oBN_ - 1
    CN_, oCN_ = _CN
    oCN = oCN_ - 1
    AM_, oAM_ = _AM
    oAM = oAM_ - 1
    BM_, oBM_ = _BM
    oBM = oBM_ - 1
    CM_, oCM_ = _CM
    oCM = oCM_ - 1
    Y_, oY_ = _Y
    s1Y = IDIMY
    oY = oY_ - s1Y - 1
    W_, oW_ = _W
    oW = oW_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            C_CBLKT[4] = N
            IERROR_[oIERROR] = 0
            _t2 = M_[oM] - 5
            if _t2 < 0:
                _p1 = 101
                continue
            _p1 = 102
            continue
        if _p1 == 101:
            IERROR_[oIERROR] = 1
            _p1 = 119
            continue
        if _p1 == 102:
            _t3 = C_CBLKT[4] - 3
            if _t3 < 0:
                _p1 = 103
                continue
            _p1 = 104
            continue
        if _p1 == 103:
            IERROR_[oIERROR] = 2
            _p1 = 119
            continue
        if _p1 == 104:
            _t4 = IDIMY - M_[oM]
            if _t4 < 0:
                _p1 = 105
                continue
            _p1 = 106
            continue
        if _p1 == 105:
            IERROR_[oIERROR] = 3
            _p1 = 119
            continue
        if _p1 == 106:
            NH = N
            C_CBLKT[0] = NP
            _t5 = C_CBLKT[0]
            if _t5 < 0:
                _p1 = 107
                continue
            if _t5 == 0:
                _p1 = 108
                continue
            _p1 = 107
            continue
        if _p1 == 107:
            NH = NH + 1
            _p1 = 108
        if _p1 == 108:
            C_CBLKT[6] = 2
            C_CBLKT[1] = 1
            while True:
                C_CBLKT[6] = C_CBLKT[6] + C_CBLKT[6]
                C_CBLKT[1] = C_CBLKT[1] + 1
                _t6 = NH - C_CBLKT[6]
                if _t6 <= 0:
                    _p1 = 110
                    _j = 110
                    break
                continue
            if _j:
                _j = 0; continue
            _p1 = 110
        if _p1 == 110:
            NL = C_CBLKT[6]
            C_CBLKT[6] = C_CBLKT[6] + C_CBLKT[6]
            NL = NL - 1
            IWAH = (C_CBLKT[1] - 2)*C_CBLKT[6] + C_CBLKT[1] + 6
            _t7 = C_CBLKT[0]
            if _t7 < 0:
                _p1 = 111
                continue
            if _t7 == 0:
                _p1 = 112
                continue
            _p1 = 111
            continue
        if _p1 == 111:
            IW1 = IWAH
            IWBH = IW1 + C_CBLKT[4]
            W_[oW+1] = float(IW1 - 1 + max(2*C_CBLKT[4], 6*M_[oM]))
            _p1 = 113
            continue
        if _p1 == 112:
            IWBH = IWAH + C_CBLKT[4] + C_CBLKT[4]
            IW1 = IWBH
            W_[oW+1] = float(IW1 - 1 + max(2*C_CBLKT[4], 6*M_[oM]))
            C_CBLKT[4] = C_CBLKT[4] - 1
            _p1 = 113
        if _p1 == 113:
            _t8 = IERROR_[oIERROR]
            if _t8 < 0:
                _p1 = 119
                continue
            if _t8 == 0:
                _p1 = 114
                continue
            _p1 = 119
            continue
        if _p1 == 114:
            IW2 = IW1 + M_[oM]
            IW3 = IW2 + M_[oM]
            IWD = IW3 + M_[oM]
            IWW = IWD + M_[oM]
            IWU = IWW + M_[oM]
            _t9 = IFLG
            if _t9 < 0:
                _p1 = 116
                continue
            if _t9 == 0:
                _p1 = 115
                continue
            _p1 = 116
            continue
        if _p1 == 115:
            compb(([NL], 0), _IERROR, _AN, _BN, _CN, (W_, oW+2), (W_, oW+IWAH), (W_, oW+IWBH))
            _p1 = 119
            continue
        if _p1 == 116:
            _t10 = MP
            if _t10 < 0:
                _p1 = 117
                continue
            if _t10 == 0:
                _p1 = 118
                continue
            _p1 = 117
            continue
        if _p1 == 117:
            blktr1(([NL], 0), _AN, _BN, _CN, _M, _AM, _BM, _CM, _IDIMY, _Y, (W_, oW+2), (W_, oW+IW1), (W_, oW+IW2), (W_, oW+IW3), (W_, oW+IWD), (W_, oW+IWW), (W_, oW+IWU), prod, cprod)
            _p1 = 119
            continue
        if _p1 == 118:
            blktr1(([NL], 0), _AN, _BN, _CN, _M, _AM, _BM, _CM, _IDIMY, _Y, (W_, oW+2), (W_, oW+IW1), (W_, oW+IW2), (W_, oW+IW3), (W_, oW+IWD), (W_, oW+IWW), (W_, oW+IWU), prodp, cprodp)
            _p1 = 119
        if _p1 == 119:
            return
        break
