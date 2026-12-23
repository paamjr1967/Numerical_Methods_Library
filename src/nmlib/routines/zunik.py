from .._rt import log
from .d1mach import d1mach
from .zdiv import zdiv
from .zlog import zlog
from .zsqrt import zsqrt

CONEI = 0.0
CONER = 1.0
ZEROI = 0.0
ZEROR = 0.0
C = [1.0, -0.20833333333333334, 0.125, 0.3342013888888889, -0.4010416666666667, 0.0703125, 
    -1.0258125964506173, 1.8464626736111112, -0.8912109375, 0.0732421875, 4.669584423426247, 
    -11.207002616222994, 8.78912353515625, -2.3640869140625, 0.112152099609375, -28.212072558200244, 
    84.63621767460073, -91.81824154324002, 42.53499874538846, -7.368794359479632, 0.22710800170898438, 
    212.57013003921713, -765.2524681411817, 1059.9904525279999, -699.5796273761325, 218.1905117442116, 
    -26.491430486951554, 0.5725014209747314, -1919.457662318407, 8061.722181737309, -13586.550006434138, 
    11655.393336864534, -5305.646978613403, 1200.9029132163525, -108.09091978839466, 1.7277275025844574, 
    20204.29133096615, -96980.59838863752, 192547.00123253153, -203400.17728041555, 122200.46498301746, 
    -41192.65496889755, 7109.514302489364, -493.915304773088, 6.074042001273483, -242919.18790055133, 
    1311763.6146629772, -2998015.9185381066, 3763271.297656404, -2813563.226586534, 1268365.2733216248, 
    -331645.1724845636, 45218.76898136273, -2499.8304818112097, 24.380529699556064, 3284469.853072038, 
    -19706819.118432228, 50952602.49266464, -74105148.21153265, 66344512.27472903, -37567176.66076335, 
    13288767.166421818, -2785618.1280864547, 308186.4046126624, -13886.08975371704, 110.01714026924674, 
    -49329253.66450996, 325573074.18576574, -939462359.6815784, 1553596899.57058, -1621080552.1083372, 
    1106842816.8230145, -495889784.2750303, 142062907.7975331, -24474062.72573873, 2243768.1779224495, 
    -84005.43360302408, 551.3358961220206, 814789096.1183121, -5866481492.051847, 18688207509.295826, 
    -34632043388.158775, 41280185579.753975, -33026599749.800724, 17954213731.1556, -6563293792.619285, 
    1559279864.8792574, -225105661.88941526, 17395107.553978164, -549842.3275722887, 3038.090510922384, 
    -14679261247.695616, 114498237732.0258, -399096175224.4665, 819218669548.5773, -1098375156081.2233, 
    1008158106865.3821, -645364869245.3765, 287900649906.1506, -87867072178.02327, 17634730606.83497, 
    -2167164983.223795, 143157876.71888897, -3871833.442572613, 18257.755474293175, 286464035717.679, 
    -2406297900028.504, 9109341185239.898, -20516899410934.438, 30565125519935.32, -31667088584785.16, 
    23348364044581.84, -12320491305598.287, 4612725780849.132, -1196552880196.1816, 205914503232.41, 
    -21822927757.529224, 1247009293.5127103, -29188388.122220814, 118838.42625678325]
CON = [0.3989422804014327, 1.2533141373155003]

def zunik(_ZRR, _ZRI, _FNU, _IKFLG, _IPMTR, _TOL, _INIT, _PHIR, _PHII, _ZETA1R, _ZETA1I, _ZETA2R, _ZETA2I, _SUMR, _SUMI, _CWRKR, _CWRKI):
    """Subsidiary to ZBESI and ZBESK"""
    ZRR = _ZRR[0][_ZRR[1]]
    ZRI = _ZRI[0][_ZRI[1]]
    FNU = _FNU[0][_FNU[1]]
    IKFLG = _IKFLG[0][_IKFLG[1]]
    IPMTR = _IPMTR[0][_IPMTR[1]]
    TOL = _TOL[0][_TOL[1]]
    INIT_, oINIT = _INIT
    PHIR_, oPHIR = _PHIR
    PHII_, oPHII = _PHII
    ZETA1R_, oZETA1R = _ZETA1R
    ZETA1I_, oZETA1I = _ZETA1I
    ZETA2R_, oZETA2R = _ZETA2R
    ZETA2I_, oZETA2I = _ZETA2I
    SUMR_, oSUMR = _SUMR
    SUMI_, oSUMI = _SUMI
    SRI_ = [0.0]
    SRR_ = [0.0]
    STI_ = [0.0]
    STR_ = [0.0]
    TI_ = [0.0]
    TR_ = [0.0]
    T2I_ = [0.0]
    T2R_ = [0.0]
    ZNI_ = [0.0]
    ZNR_ = [0.0]
    IDUM_ = [0]
    AC = CRFNI = CRFNR = RFN = SI = SR = TEST = 0.0
    I = K = L = 0
    CWRKR_, oCWRKR_ = _CWRKR
    oCWRKR = oCWRKR_ - 1
    CWRKI_, oCWRKI_ = _CWRKI
    oCWRKI = oCWRKI_ - 1
    _j = 0
    if INIT_[oINIT] == 0:
        _p1 = 0
        while True:
            if _p1 == 0:
                RFN = 1.0/FNU
                TEST = d1mach(([1], 0))*1000.0
                AC = FNU*TEST
                if not (abs(ZRR) > AC or abs(ZRI) > AC):
                    ZETA1R_[oZETA1R] = 2.0*abs(log(TEST)) + FNU
                    ZETA1I_[oZETA1I] = 0.0
                    ZETA2R_[oZETA2R] = FNU
                    ZETA2I_[oZETA2I] = 0.0
                    PHIR_[oPHIR] = 1.0
                    PHII_[oPHII] = 0.0
                    return
                TR_[0] = ZRR*RFN
                TI_[0] = ZRI*RFN
                SR = CONER + (TR_[0]*TR_[0] - TI_[0]*TI_[0])
                SI = CONEI + (TR_[0]*TI_[0] + TI_[0]*TR_[0])
                zsqrt(([SR], 0), ([SI], 0), (SRR_, 0), (SRI_, 0))
                STR_[0] = CONER + SRR_[0]
                STI_[0] = CONEI + SRI_[0]
                zdiv((STR_, 0), (STI_, 0), (TR_, 0), (TI_, 0), (ZNR_, 0), (ZNI_, 0))
                zlog((ZNR_, 0), (ZNI_, 0), (STR_, 0), (STI_, 0), (IDUM_, 0))
                ZETA1R_[oZETA1R] = FNU*STR_[0]
                ZETA1I_[oZETA1I] = FNU*STI_[0]
                ZETA2R_[oZETA2R] = FNU*SRR_[0]
                ZETA2I_[oZETA2I] = FNU*SRI_[0]
                zdiv(([CONER], 0), ([CONEI], 0), (SRR_, 0), (SRI_, 0), (TR_, 0), (TI_, 0))
                SRR_[0] = TR_[0]*RFN
                SRI_[0] = TI_[0]*RFN
                zsqrt((SRR_, 0), (SRI_, 0), (CWRKR_, oCWRKR+16), (CWRKI_, oCWRKI+16))
                PHIR_[oPHIR] = CWRKR_[oCWRKR+16]*CON[IKFLG-1]
                PHII_[oPHII] = CWRKI_[oCWRKI+16]*CON[IKFLG-1]
                if IPMTR != 0:
                    return
                zdiv(([CONER], 0), ([CONEI], 0), ([SR], 0), ([SI], 0), (T2R_, 0), (T2I_, 0))
                CWRKR_[oCWRKR+1] = CONER
                CWRKI_[oCWRKI+1] = CONEI
                CRFNR = CONER
                CRFNI = CONEI
                AC = 1.0
                L = 1
                _r2 = range(2, 16)
                for K in _r2:
                    SR = ZEROR
                    SI = ZEROI
                    for J in range(1, K + 1):
                        L = L + 1
                        STR_[0] = SR*T2R_[0] - SI*T2I_[0] + C[L-1]
                        SI = SR*T2I_[0] + SI*T2R_[0]
                        SR = STR_[0]
                    STR_[0] = CRFNR*SRR_[0] - CRFNI*SRI_[0]
                    CRFNI = CRFNR*SRI_[0] + CRFNI*SRR_[0]
                    CRFNR = STR_[0]
                    CWRKR_[oCWRKR+K] = CRFNR*SR - CRFNI*SI
                    CWRKI_[oCWRKI+K] = CRFNR*SI + CRFNI*SR
                    AC = AC*RFN
                    TEST = abs(CWRKR_[oCWRKR+K]) + abs(CWRKI_[oCWRKI+K])
                    if AC < TOL and TEST < TOL:
                        _p1 = 30
                        _j = 30
                        break
                else: K = _r2.start + len(_r2)*_r2.step
                if _j:
                    _j = 0; continue
                K = 15
                _p1 = 30
            if _p1 == 30:
                INIT_[oINIT] = K
            break
    if IKFLG == 2:
        SR = ZEROR
        SI = ZEROI
        TR_[0] = CONER
        for I in range(1, INIT_[oINIT] + 1):
            SR = SR + TR_[0]*CWRKR_[oCWRKR+I]
            SI = SI + TR_[0]*CWRKI_[oCWRKI+I]
            TR_[0] = -TR_[0]
        SUMR_[oSUMR] = SR
        SUMI_[oSUMI] = SI
        PHIR_[oPHIR] = CWRKR_[oCWRKR+16]*CON[1]
        PHII_[oPHII] = CWRKI_[oCWRKI+16]*CON[1]
        return
    SR = ZEROR
    SI = ZEROI
    for I in range(1, INIT_[oINIT] + 1):
        SR = SR + CWRKR_[oCWRKR+I]
        SI = SI + CWRKI_[oCWRKI+I]
    SUMR_[oSUMR] = SR
    SUMI_[oSUMI] = SI
    PHIR_[oPHIR] = CWRKR_[oCWRKR+16]*CON[0]
    PHII_[oPHII] = CWRKI_[oCWRKI+16]*CON[0]
    return
