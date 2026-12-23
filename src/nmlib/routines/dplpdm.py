from .._rt import _common, _io, _pad
from .dasum import dasum
from .dpnnzr import dpnnzr
from .la05ad import la05ad
from .xermsg import xermsg

C_LA05DD = _common('LA05DD', 7)

def dplpdm(_MRELAS, _NVARS, _LMX, _LBM, _NREDC, _INFO, _IOPT, _IBASIS, _IMAT, _IBRC, _IPR, _IWR, _IND, _IBB, _ANORM, _EPS, _UU, _GG, _AMAT, _BASMAT, _CSC, _WR, _SINGLR, _REDBAS):
    """Subsidiary to DSPLP"""
    MRELAS = _MRELAS[0][_MRELAS[1]]
    NVARS = _NVARS[0][_NVARS[1]]
    LMX = _LMX[0][_LMX[1]]
    LBM = _LBM[0][_LBM[1]]
    NREDC_, oNREDC = _NREDC
    INFO_, oINFO = _INFO
    IOPT = _IOPT[0][_IOPT[1]]
    ANORM_, oANORM = _ANORM
    EPS = _EPS[0][_EPS[1]]
    UU_, oUU = _UU
    GG_, oGG = _GG
    SINGLR_, oSINGLR = _SINGLR
    REDBAS_, oREDBAS = _REDBAS
    AIJ_ = [0.0]
    NZBM_ = [0]
    I_ = [0]
    IPLACE_ = [0]
    ONE = ZERO = 0.0
    XERN3 = '                '
    K = J = 0
    IBASIS_, oIBASIS_ = _IBASIS
    oIBASIS = oIBASIS_ - 1
    IMAT_, oIMAT_ = _IMAT
    oIMAT = oIMAT_ - 1
    IBRC_, oIBRC_ = _IBRC
    s1IBRC = LBM
    oIBRC = oIBRC_ - s1IBRC - 1
    IPR_, oIPR_ = _IPR
    oIPR = oIPR_ - 1
    IWR_, oIWR_ = _IWR
    oIWR = oIWR_ - 1
    IND_, oIND_ = _IND
    oIND = oIND_ - 1
    IBB_, oIBB_ = _IBB
    oIBB = oIBB_ - 1
    AMAT_, oAMAT_ = _AMAT
    oAMAT = oAMAT_ - 1
    BASMAT_, oBASMAT_ = _BASMAT
    oBASMAT = oBASMAT_ - 1
    CSC_, oCSC_ = _CSC
    oCSC = oCSC_ - 1
    WR_, oWR_ = _WR
    oWR = oWR_ - 1
    ZERO = 0.0
    ONE = 1.0
    NZBM_[0] = 0
    for K in range(1, MRELAS + 1):
        J = IBASIS_[oIBASIS+K]
        if J > NVARS:
            NZBM_[0] = NZBM_[0] + 1
            if IND_[oIND+J] == 2:
                BASMAT_[oBASMAT+NZBM_[0]] = ONE
            else:
                BASMAT_[oBASMAT+NZBM_[0]] = -ONE
            IBRC_[oIBRC+NZBM_[0]+s1IBRC] = J - NVARS
            IBRC_[oIBRC+NZBM_[0]+2*s1IBRC] = K
        else:
            I_[0] = 0
            while True:
                dpnnzr((I_, 0), (AIJ_, 0), (IPLACE_, 0), _AMAT, _IMAT, ([J], 0))
                if I_[0] > 0:
                    NZBM_[0] = NZBM_[0] + 1
                    BASMAT_[oBASMAT+NZBM_[0]] = AIJ_[0]*CSC_[oCSC+J]
                    IBRC_[oIBRC+NZBM_[0]+s1IBRC] = I_[0]
                    IBRC_[oIBRC+NZBM_[0]+2*s1IBRC] = K
                    continue
                break
    SINGLR_[oSINGLR] = False
    ANORM_[oANORM] = dasum((NZBM_, 0), _BASMAT, ([1], 0))
    C_LA05DD[0] = EPS*ANORM_[oANORM]
    NREDC_[oNREDC] = NREDC_[oNREDC] + 1
    REDBAS_[oREDBAS] = True
    la05ad(_BASMAT, _IBRC, (NZBM_, 0), _LBM, _MRELAS, _IPR, _IWR, _WR, _GG, _UU)
    if GG_[oGG] >= ZERO:
        return
    if GG_[oGG] == -7.0:
        xermsg((['SLATEC'], 0), (['DPLPDM'], 0), (['IN DSPLP, SHORT ON STORAGE FOR LA05AD.  ' + 'USE PRGOPT(*) TO GIVE MORE.'], 0), ([28], 0), _IOPT)
        INFO_[oINFO] = -28
    elif GG_[oGG] == -5.0:
        SINGLR_[oSINGLR] = True
    else:
        XERN3 = _pad(_io.sformat('(1PE15.6)', [GG_[oGG]]), 16)
        xermsg((['SLATEC'], 0), (['DPLPDM'], 0), (['IN DSPLP, LA05AD RETURNED ERROR FLAG = ' + XERN3], 0), ([27], 0), _IOPT)
        INFO_[oINFO] = -27
    return
