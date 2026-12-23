from .._rt import _common, _idiv, _imod, _pow
from .xermsg import xermsg

C_DXBLK3 = _common('DXBLK3', 23)

def dxc210(_K, _Z, _J, _IERROR):
    """To provide double-precision floating-point arithmetic with an extended exponent range."""
    K = _K[0][_K[1]]
    Z_, oZ = _Z
    J_, oJ = _J
    IERROR_, oIERROR = _IERROR
    M = KA = KA1 = KA2 = NM1 = NP1 = IT = IC = ID = II = I = JA = 0
    IERROR_[oIERROR] = 0
    if K == 0:
        J_[oJ] = 0
        Z_[oZ] = 1.0
        return
    M = C_DXBLK3[1]
    KA = abs(K)
    KA1 = _idiv(KA, M)
    KA2 = _imod(KA, M)
    if KA1 >= M:
        xermsg((['SLATEC'], 0), (['DXC210'], 0), (['K too large'], 0), ([208], 0), ([1], 0))
        IERROR_[oIERROR] = 208
        return
    NM1 = C_DXBLK3[0] - 1
    NP1 = C_DXBLK3[0] + 1
    IT = KA2*C_DXBLK3[NP1+1]
    IC = _idiv(IT, M)
    ID = _imod(IT, M)
    Z_[oZ] = float(ID)
    if not KA1 > 0:
        for II in range(1, NM1 + 1):
            I = NP1 - II
            IT = KA2*C_DXBLK3[I+1] + IC
            IC = _idiv(IT, M)
            ID = _imod(IT, M)
            Z_[oZ] = Z_[oZ]/M + ID
        JA = KA*C_DXBLK3[2] + IC
    else:
        for II in range(1, NM1 + 1):
            I = NP1 - II
            IT = KA2*C_DXBLK3[I+1] + KA1*C_DXBLK3[I+2] + IC
            IC = _idiv(IT, M)
            ID = _imod(IT, M)
            Z_[oZ] = Z_[oZ]/M + ID
        JA = KA*C_DXBLK3[2] + KA1*C_DXBLK3[3] + IC
    Z_[oZ] = Z_[oZ]/M
    if K > 0:
        J_[oJ] = JA + 1
        Z_[oZ] = _pow(10.0, Z_[oZ] - 1.0)
        return
    J_[oJ] = -JA
    Z_[oZ] = _pow(10.0, -Z_[oZ])
    return
