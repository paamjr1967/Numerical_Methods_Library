"""Translated from eigen/genv.c of the GNU Scientific Library 2.9.
Copyright (C) 2007 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv
from .._types import _gsl_vector_complex_view, _gsl_vector_view, gsl_eigen_genv_workspace, gsl_matrix

def gsl_eigen_genv_alloc(n):
    if n == 0:
        gsl_error('matrix dimension must be positive integer', 4)
        return None
    w = gsl_eigen_genv_workspace()
    if w is None:
        gsl_error('failed to allocate space for workspace', 8)
        return None
    w.size = n
    w.Q = None
    w.Z = None
    w.gen_workspace_p = gsl_eigen_gen_alloc(n)
    if w.gen_workspace_p is None:
        gsl_eigen_genv_free(w)
        gsl_error('failed to allocate space for gen workspace', 8)
        return None
    gsl_eigen_gen_params(1, 1, 1, w.gen_workspace_p)
    w.work1 = gsl_vector_alloc(n)
    w.work2 = gsl_vector_alloc(n)
    w.work3 = gsl_vector_alloc(n)
    w.work4 = gsl_vector_alloc(n)
    w.work5 = gsl_vector_alloc(n)
    w.work6 = gsl_vector_alloc(n)
    if ((((w.work1 is None or w.work2 is None) or w.work3 is None) or w.work4 is None) or w.work5 is None) or w.work6 is None:
        gsl_eigen_genv_free(w)
        gsl_error('failed to allocate space for additional workspace', 8)
        return None
    return w

def gsl_eigen_genv_free(w):
    if not w is not None:
        return
    if w.gen_workspace_p is not None:
        gsl_eigen_gen_free(w.gen_workspace_p)
    if w.work1 is not None:
        gsl_vector_free(w.work1)
    if w.work2 is not None:
        gsl_vector_free(w.work2)
    if w.work3 is not None:
        gsl_vector_free(w.work3)
    if w.work4 is not None:
        gsl_vector_free(w.work4)
    if w.work5 is not None:
        gsl_vector_free(w.work5)
    if w.work6 is not None:
        gsl_vector_free(w.work6)

def gsl_eigen_genv(A, B, alpha, beta, evec, w):
    N = A.size1
    if N != A.size2:
        gsl_error('matrix must be square to compute eigenvalues', 20)
        return 20
    elif N != B.size1 or N != B.size2:
        gsl_error('B matrix dimensions must match A', 19)
        return 19
    elif alpha.size != N or beta.size != N:
        gsl_error('eigenvalue vector must match matrix size', 19)
        return 19
    elif w.size != N:
        gsl_error('matrix size does not match workspace', 19)
        return 19
    elif evec.size1 != N:
        gsl_error('eigenvector matrix has wrong size', 19)
        return 19
    else:
        Z = gsl_matrix()
        Z.size1 = N
        Z.size2 = N
        Z.tda = 2 * N
        Z.data = evec.data
        Z.block = None
        Z.owner = 0
        s = gsl_eigen_gen_QZ(A, B, alpha, beta, w.Q, Z, w.gen_workspace_p)
        if w.Z is not None:
            gsl_matrix_memcpy(w.Z, Z)
        if s == 0:
            s = genv_get_right_eigenvectors(A, B, Z, evec, w)
            if s == 0:
                genv_normalize_eigenvectors(alpha, evec)
        return s

def gsl_eigen_genv_QZ(A, B, alpha, beta, evec, Q, Z, w):
    if Q is not None and (A.size1 != Q.size1 or A.size1 != Q.size2):
        gsl_error('Q matrix has wrong dimensions', 19)
        return 19
    elif Z is not None and (A.size1 != Z.size1 or A.size1 != Z.size2):
        gsl_error('Z matrix has wrong dimensions', 19)
        return 19
    else:
        w.Q = Q
        w.Z = Z
        s = gsl_eigen_genv(A, B, alpha, beta, evec, w)
        w.Q = None
        w.Z = None
        return s

def genv_get_right_eigenvectors(S, T, Z, evec, w):
    N = w.size
    small = 2.2250738585072014e-308 * N / 2.220446049250313e-16
    big = 1.0 / small if small else _fdiv(1.0, small)
    bignum = _fdiv(1.0, 2.2250738585072014e-308 * N)
    temp = [0.0]
    temp2 = [0.0]
    acoef = [0.0]
    bcoefr = [0.0]
    bcoefi = [0.0]
    scale = [0.0]
    z_zero = [0.0, 0.0]
    z_one = [0.0, 0.0]
    bdiag = [0.0, 0.0]
    sum = [0.0] * 4
    ecol = _gsl_vector_complex_view()
    re = _gsl_vector_view()
    im = _gsl_vector_view()
    re2 = _gsl_vector_view()
    im2 = _gsl_vector_view()
    z_zero[0] = 0.0
    z_zero[1] = 0.0
    z_one[0] = 1.0
    z_one[1] = 0.0
    anorm = abs(S.data[0][S.data[1] + 0 * S.tda + 0])
    if N > 1:
        anorm += abs(S.data[0][S.data[1] + 1 * S.tda + 0])
    bnorm = abs(T.data[0][T.data[1] + 0 * T.tda + 0])
    gsl_vector_set(w.work1, 0, 0.0)
    gsl_vector_set(w.work2, 0, 0.0)
    for j in range(1, N):
        temp2[0] = 0.0
        temp[0] = temp2[0]
        if S.data[0][S.data[1] + j * S.tda + (j - 1 & 18446744073709551615)] == 0.0:
            end = j
        else:
            end = j - 1 & 18446744073709551615
        for i in range(end):
            temp[0] += abs(S.data[0][S.data[1] + i * S.tda + j])
            temp2[0] += abs(T.data[0][T.data[1] + i * T.tda + j])
        gsl_vector_set(w.work1, j, temp[0])
        gsl_vector_set(w.work2, j, temp2[0])
        for i in range(end, j + 2 if j + 2 < N else N):
            temp[0] += abs(S.data[0][S.data[1] + i * S.tda + j])
            temp2[0] += abs(T.data[0][T.data[1] + i * T.tda + j])
        anorm = anorm if anorm > temp[0] else temp[0]
        bnorm = bnorm if bnorm > temp2[0] else temp2[0]
    else:
        j = max(1, N)
    ascale = _fdiv(1.0, anorm if anorm > 2.2250738585072014e-308 else 2.2250738585072014e-308)
    bscale = _fdiv(1.0, bnorm if bnorm > 2.2250738585072014e-308 else 2.2250738585072014e-308)
    complex_pair = 0
    for k in range(N):
        je = N - 1 - k & 18446744073709551615
        if complex_pair:
            complex_pair = 0
            continue
        nw = 1
        if je > 0:
            if S.data[0][S.data[1] + je * S.tda + (je - 1 & 18446744073709551615)] != 0.0:
                complex_pair = 1
                nw = 2
        if not complex_pair:
            if abs(S.data[0][S.data[1] + je * S.tda + je]) <= 2.2250738585072014e-308 and abs(T.data[0][T.data[1] + je * T.tda + je]) <= 2.2250738585072014e-308:
                for i in range(N):
                    gsl_matrix_complex_set(evec, i, je, z_zero)
                gsl_matrix_complex_set(evec, je, je, z_one)
                continue
            for i in range(N):
                gsl_vector_set(w.work3, i, 0.0)
        else:
            for i in range(N):
                gsl_vector_set(w.work3, i, 0.0)
                gsl_vector_set(w.work4, i, 0.0)
        if not complex_pair:
            temp[0] = _fdiv(1.0, 2.2250738585072014e-308 if 2.2250738585072014e-308 > (abs(S.data[0][S.data[1] + je * S.tda + je]) * ascale if abs(S.data[0][S.data[1] + je * S.tda + je]) * ascale > abs(T.data[0][T.data[1] + je * T.tda + je]) * bscale else abs(T.data[0][T.data[1] + je * T.tda + je]) * bscale) else abs(S.data[0][S.data[1] + je * S.tda + je]) * ascale if abs(S.data[0][S.data[1] + je * S.tda + je]) * ascale > abs(T.data[0][T.data[1] + je * T.tda + je]) * bscale else abs(T.data[0][T.data[1] + je * T.tda + je]) * bscale)
            salfar = temp[0] * S.data[0][S.data[1] + je * S.tda + je] * ascale
            sbeta = temp[0] * T.data[0][T.data[1] + je * T.tda + je] * bscale
            acoef[0] = sbeta * ascale
            bcoefr[0] = salfar * bscale
            bcoefi[0] = 0.0
            scale[0] = 1.0
            lsa = 1 if abs(sbeta) >= 2.2250738585072014e-308 and abs(acoef[0]) < small else 0
            lsb = 1 if abs(salfar) >= 2.2250738585072014e-308 and abs(bcoefr[0]) < small else 0
            if lsa:
                scale[0] = _fdiv(small, abs(sbeta)) * (anorm if anorm < big else big)
            if lsb:
                scale[0] = scale[0] if scale[0] > _fdiv(small, abs(salfar)) * (bnorm if bnorm < big else big) else _fdiv(small, abs(salfar)) * (bnorm if bnorm < big else big)
            if lsa or lsb:
                scale[0] = scale[0] if scale[0] < _fdiv(1.0, 2.2250738585072014e-308 * (1.0 if 1.0 > (abs(acoef[0]) if abs(acoef[0]) > abs(bcoefr[0]) else abs(bcoefr[0])) else abs(acoef[0]) if abs(acoef[0]) > abs(bcoefr[0]) else abs(bcoefr[0]))) else _fdiv(1.0, 2.2250738585072014e-308 * (1.0 if 1.0 > (abs(acoef[0]) if abs(acoef[0]) > abs(bcoefr[0]) else abs(bcoefr[0])) else abs(acoef[0]) if abs(acoef[0]) > abs(bcoefr[0]) else abs(bcoefr[0])))
                if lsa:
                    acoef[0] = ascale * (scale[0] * sbeta)
                else:
                    acoef[0] *= scale[0]
                if lsb:
                    bcoefr[0] = bscale * (scale[0] * salfar)
                else:
                    bcoefr[0] *= scale[0]
            acoefa = abs(acoef[0])
            bcoefa = abs(bcoefr[0])
            gsl_vector_set(w.work3, je, 1.0)
            xmax = 1.0
            for i in range(je):
                gsl_vector_set(w.work3, i, bcoefr[0] * T.data[0][T.data[1] + i * T.tda + je] - acoef[0] * S.data[0][S.data[1] + i * S.tda + je])
        else:
            vs = gsl_matrix_const_submatrix(S, je - 1 & 18446744073709551615, je - 1 & 18446744073709551615, 2, 2)
            vt = gsl_matrix_const_submatrix(T, je - 1 & 18446744073709551615, je - 1 & 18446744073709551615, 2, 2)
            gsl_schur_gen_eigvals(vs.matrix, vt.matrix, (bcoefr, 0), (temp2, 0), (bcoefi, 0), (acoef, 0), (temp, 0))
            if bcoefi[0] == 0.0:
                gsl_error('gsl_schur_gen_eigvals failed on complex block', -1)
                return -1
            acoefa = abs(acoef[0])
            bcoefa = abs(bcoefr[0]) + abs(bcoefi[0])
            scale[0] = 1.0
            if acoefa * 2.220446049250313e-16 < 2.2250738585072014e-308 and acoefa >= 2.2250738585072014e-308:
                scale[0] = 1.0020841800044864e-292 / acoefa if acoefa else _fdiv(1.0020841800044864e-292, acoefa)
            if bcoefa * 2.220446049250313e-16 < 2.2250738585072014e-308 and bcoefa >= 2.2250738585072014e-308:
                scale[0] = scale[0] if scale[0] > (1.0020841800044864e-292 / bcoefa if bcoefa else _fdiv(1.0020841800044864e-292, bcoefa)) else 1.0020841800044864e-292 / bcoefa if bcoefa else _fdiv(1.0020841800044864e-292, bcoefa)
            if 2.2250738585072014e-308 * acoefa > ascale:
                scale[0] = _fdiv(ascale, 2.2250738585072014e-308 * acoefa)
            if 2.2250738585072014e-308 * bcoefa > bscale:
                scale[0] = scale[0] if scale[0] < _fdiv(bscale, 2.2250738585072014e-308 * bcoefa) else _fdiv(bscale, 2.2250738585072014e-308 * bcoefa)
            if scale[0] != 1.0:
                acoef[0] *= scale[0]
                acoefa = abs(acoef[0])
                bcoefr[0] *= scale[0]
                bcoefi[0] *= scale[0]
                bcoefa = abs(bcoefr[0]) + abs(bcoefi[0])
            temp[0] = acoef[0] * S.data[0][S.data[1] + je * S.tda + (je - 1 & 18446744073709551615)]
            temp2r = acoef[0] * S.data[0][S.data[1] + je * S.tda + je] - bcoefr[0] * T.data[0][T.data[1] + je * T.tda + je]
            temp2i = -bcoefi[0] * T.data[0][T.data[1] + je * T.tda + je]
            if abs(temp[0]) >= abs(temp2r) + abs(temp2i):
                gsl_vector_set(w.work3, je, 1.0)
                gsl_vector_set(w.work4, je, 0.0)
                gsl_vector_set(w.work3, je - 1 & 18446744073709551615, -temp2r / temp[0] if temp[0] else _fdiv(-temp2r, temp[0]))
                gsl_vector_set(w.work4, je - 1 & 18446744073709551615, -temp2i / temp[0] if temp[0] else _fdiv(-temp2i, temp[0]))
            else:
                gsl_vector_set(w.work3, je - 1 & 18446744073709551615, 1.0)
                gsl_vector_set(w.work4, je - 1 & 18446744073709551615, 0.0)
                temp[0] = acoef[0] * S.data[0][S.data[1] + (je - 1 & 18446744073709551615) * S.tda + je]
                gsl_vector_set(w.work3, je, (bcoefr[0] * T.data[0][T.data[1] + (je - 1 & 18446744073709551615) * T.tda + (je - 1 & 18446744073709551615)] - acoef[0] * S.data[0][S.data[1] + (je - 1 & 18446744073709551615) * S.tda + (je - 1 & 18446744073709551615)]) / temp[0] if temp[0] else _fdiv(bcoefr[0] * T.data[0][T.data[1] + (je - 1 & 18446744073709551615) * T.tda + (je - 1 & 18446744073709551615)] - acoef[0] * S.data[0][S.data[1] + (je - 1 & 18446744073709551615) * S.tda + (je - 1 & 18446744073709551615)], temp[0]))
                gsl_vector_set(w.work4, je, bcoefi[0] * T.data[0][T.data[1] + (je - 1 & 18446744073709551615) * T.tda + (je - 1 & 18446744073709551615)] / temp[0] if temp[0] else _fdiv(bcoefi[0] * T.data[0][T.data[1] + (je - 1 & 18446744073709551615) * T.tda + (je - 1 & 18446744073709551615)], temp[0]))
            xmax = abs(w.work3.data[0][w.work3.data[1] + je * w.work3.stride]) + abs(w.work4.data[0][w.work4.data[1] + je * w.work4.stride]) if abs(w.work3.data[0][w.work3.data[1] + je * w.work3.stride]) + abs(w.work4.data[0][w.work4.data[1] + je * w.work4.stride]) > abs(w.work3.data[0][w.work3.data[1] + (je - 1 & 18446744073709551615) * w.work3.stride]) + abs(w.work4.data[0][w.work4.data[1] + (je - 1 & 18446744073709551615) * w.work4.stride]) else abs(w.work3.data[0][w.work3.data[1] + (je - 1 & 18446744073709551615) * w.work3.stride]) + abs(w.work4.data[0][w.work4.data[1] + (je - 1 & 18446744073709551615) * w.work4.stride])
            creala = acoef[0] * w.work3.data[0][w.work3.data[1] + (je - 1 & 18446744073709551615) * w.work3.stride]
            cimaga = acoef[0] * w.work4.data[0][w.work4.data[1] + (je - 1 & 18446744073709551615) * w.work4.stride]
            crealb = bcoefr[0] * w.work3.data[0][w.work3.data[1] + (je - 1 & 18446744073709551615) * w.work3.stride] - bcoefi[0] * w.work4.data[0][w.work4.data[1] + (je - 1 & 18446744073709551615) * w.work4.stride]
            cimagb = bcoefi[0] * w.work3.data[0][w.work3.data[1] + (je - 1 & 18446744073709551615) * w.work3.stride] + bcoefr[0] * w.work4.data[0][w.work4.data[1] + (je - 1 & 18446744073709551615) * w.work4.stride]
            cre2a = acoef[0] * w.work3.data[0][w.work3.data[1] + je * w.work3.stride]
            cim2a = acoef[0] * w.work4.data[0][w.work4.data[1] + je * w.work4.stride]
            cre2b = bcoefr[0] * w.work3.data[0][w.work3.data[1] + je * w.work3.stride] - bcoefi[0] * w.work4.data[0][w.work4.data[1] + je * w.work4.stride]
            cim2b = bcoefi[0] * w.work3.data[0][w.work3.data[1] + je * w.work3.stride] + bcoefr[0] * w.work4.data[0][w.work4.data[1] + je * w.work4.stride]
            for i in range(je - 1 & 18446744073709551615):
                gsl_vector_set(w.work3, i, -creala * S.data[0][S.data[1] + i * S.tda + (je - 1 & 18446744073709551615)] + crealb * T.data[0][T.data[1] + i * T.tda + (je - 1 & 18446744073709551615)] - cre2a * S.data[0][S.data[1] + i * S.tda + je] + cre2b * T.data[0][T.data[1] + i * T.tda + je])
                gsl_vector_set(w.work4, i, -cimaga * S.data[0][S.data[1] + i * S.tda + (je - 1 & 18446744073709551615)] + cimagb * T.data[0][T.data[1] + i * T.tda + (je - 1 & 18446744073709551615)] - cim2a * S.data[0][S.data[1] + i * S.tda + je] + cim2b * T.data[0][T.data[1] + i * T.tda + je])
        dmin = 2.2250738585072014e-308 if 2.2250738585072014e-308 > (2.220446049250313e-16 * acoefa * anorm if 2.220446049250313e-16 * acoefa * anorm > 2.220446049250313e-16 * bcoefa * bnorm else 2.220446049250313e-16 * bcoefa * bnorm) else 2.220446049250313e-16 * acoefa * anorm if 2.220446049250313e-16 * acoefa * anorm > 2.220446049250313e-16 * bcoefa * bnorm else 2.220446049250313e-16 * bcoefa * bnorm
        il2by2 = 0
        for is_ in range(je - nw, 0 - 1, -1):
            j = is_ & 18446744073709551615
            if not il2by2 and j > 0:
                if S.data[0][S.data[1] + j * S.tda + (j - 1 & 18446744073709551615)] != 0.0:
                    il2by2 = 1
                    continue
            bdiag[0] = T.data[0][T.data[1] + j * T.tda + j]
            if il2by2:
                na = 2
                bdiag[1] = T.data[0][T.data[1] + (j + 1) * T.tda + (j + 1)]
            else:
                na = 1
            if nw == 1:
                sv = gsl_matrix_const_submatrix(S, j, j, na, na)
                xv = _gsl_vector_view()
                bv = _gsl_vector_view()
                bv = gsl_vector_subvector(w.work3, j, na)
                xv = gsl_vector_view_array_with_stride((sum, 0), 2, na)
                gsl_schur_solve_equation(acoef[0], sv.matrix, bcoefr[0], bdiag[0], bdiag[1], bv.vector, xv.vector, (scale, 0), (temp, 0), dmin)
            else:
                bdat = [0.0] * 4
                sv = gsl_matrix_const_submatrix(S, j, j, na, na)
                xv_1 = gsl_vector_complex_view_array((sum, 0), na)
                bv_1 = gsl_vector_complex_view_array((bdat, 0), na)
                z = [0.0, 0.0]
                bdat[0] = w.work3.data[0][w.work3.data[1] + j * w.work3.stride]
                bdat[1] = w.work4.data[0][w.work4.data[1] + j * w.work4.stride]
                if na == 2:
                    bdat[2] = w.work3.data[0][w.work3.data[1] + (j + 1) * w.work3.stride]
                    bdat[3] = w.work4.data[0][w.work4.data[1] + (j + 1) * w.work4.stride]
                z[0] = bcoefr[0]
                z[1] = bcoefi[0]
                gsl_schur_solve_equation_z(acoef[0], sv.matrix, (z, 0), bdiag[0], bdiag[1], bv_1.vector, xv_1.vector, (scale, 0), (temp, 0), dmin)
            if scale[0] < 1.0:
                for jr in range(je + 1):
                    gsl_vector_set(w.work3, jr, scale[0] * w.work3.data[0][w.work3.data[1] + jr * w.work3.stride])
                    if nw == 2:
                        gsl_vector_set(w.work4, jr, scale[0] * w.work4.data[0][w.work4.data[1] + jr * w.work4.stride])
            xmax = scale[0] * xmax if scale[0] * xmax > temp[0] else temp[0]
            for jr in range(na):
                gsl_vector_set(w.work3, j + jr, sum[jr * na])
                if nw == 2:
                    gsl_vector_set(w.work4, j + jr, sum[jr * na + 1])
            if j > 0:
                xscale = _fdiv(1.0, 1.0 if 1.0 > xmax else xmax)
                temp[0] = acoefa * w.work1.data[0][w.work1.data[1] + j * w.work1.stride] + bcoefa * w.work2.data[0][w.work2.data[1] + j * w.work2.stride]
                if il2by2:
                    temp[0] = temp[0] if temp[0] > acoefa * w.work1.data[0][w.work1.data[1] + (j + 1) * w.work1.stride] + bcoefa * w.work2.data[0][w.work2.data[1] + (j + 1) * w.work2.stride] else acoefa * w.work1.data[0][w.work1.data[1] + (j + 1) * w.work1.stride] + bcoefa * w.work2.data[0][w.work2.data[1] + (j + 1) * w.work2.stride]
                temp[0] = temp[0] if temp[0] > (acoefa if acoefa > bcoefa else bcoefa) else acoefa if acoefa > bcoefa else bcoefa
                if temp[0] > bignum * xscale:
                    for jr in range(je + 1):
                        gsl_vector_set(w.work3, jr, xscale * w.work3.data[0][w.work3.data[1] + jr * w.work3.stride])
                        if nw == 2:
                            gsl_vector_set(w.work4, jr, xscale * w.work4.data[0][w.work4.data[1] + jr * w.work4.stride])
                    xmax *= xscale
                for ja in range(na):
                    if complex_pair:
                        creala = acoef[0] * w.work3.data[0][w.work3.data[1] + (j + ja) * w.work3.stride]
                        cimaga = acoef[0] * w.work4.data[0][w.work4.data[1] + (j + ja) * w.work4.stride]
                        crealb = bcoefr[0] * w.work3.data[0][w.work3.data[1] + (j + ja) * w.work3.stride] - bcoefi[0] * w.work4.data[0][w.work4.data[1] + (j + ja) * w.work4.stride]
                        cimagb = bcoefi[0] * w.work3.data[0][w.work3.data[1] + (j + ja) * w.work3.stride] + bcoefr[0] * w.work4.data[0][w.work4.data[1] + (j + ja) * w.work4.stride]
                        for jr in range((j - 1 & 18446744073709551615) + 1):
                            gsl_vector_set(w.work3, jr, w.work3.data[0][w.work3.data[1] + jr * w.work3.stride] - creala * S.data[0][S.data[1] + jr * S.tda + (j + ja)] + crealb * T.data[0][T.data[1] + jr * T.tda + (j + ja)])
                            gsl_vector_set(w.work4, jr, w.work4.data[0][w.work4.data[1] + jr * w.work4.stride] - cimaga * S.data[0][S.data[1] + jr * S.tda + (j + ja)] + cimagb * T.data[0][T.data[1] + jr * T.tda + (j + ja)])
                    else:
                        creala = acoef[0] * w.work3.data[0][w.work3.data[1] + (j + ja) * w.work3.stride]
                        crealb = bcoefr[0] * w.work3.data[0][w.work3.data[1] + (j + ja) * w.work3.stride]
                        for jr in range((j - 1 & 18446744073709551615) + 1):
                            gsl_vector_set(w.work3, jr, w.work3.data[0][w.work3.data[1] + jr * w.work3.stride] - creala * S.data[0][S.data[1] + jr * S.tda + (j + ja)] + crealb * T.data[0][T.data[1] + jr * T.tda + (j + ja)])
            il2by2 = 0
        for jr in range(N):
            gsl_vector_set(w.work5, jr, w.work3.data[0][w.work3.data[1] + 0 * w.work3.stride] * Z.data[0][Z.data[1] + jr * Z.tda + 0])
            if nw == 2:
                gsl_vector_set(w.work6, jr, w.work4.data[0][w.work4.data[1] + 0 * w.work4.stride] * Z.data[0][Z.data[1] + jr * Z.tda + 0])
        for jc in range(1, je + 1):
            for jr in range(N):
                gsl_vector_set(w.work5, jr, w.work5.data[0][w.work5.data[1] + jr * w.work5.stride] + w.work3.data[0][w.work3.data[1] + jc * w.work3.stride] * Z.data[0][Z.data[1] + jr * Z.tda + jc])
                if nw == 2:
                    gsl_vector_set(w.work6, jr, w.work6.data[0][w.work6.data[1] + jr * w.work6.stride] + w.work4.data[0][w.work4.data[1] + jc * w.work4.stride] * Z.data[0][Z.data[1] + jr * Z.tda + jc])
        if complex_pair:
            ecol = gsl_matrix_complex_column(evec, je - 1 & 18446744073709551615)
            re = gsl_vector_complex_real(ecol.vector)
            im = gsl_vector_complex_imag(ecol.vector)
            ecol = gsl_matrix_complex_column(evec, je)
            re2 = gsl_vector_complex_real(ecol.vector)
            im2 = gsl_vector_complex_imag(ecol.vector)
        else:
            ecol = gsl_matrix_complex_column(evec, je)
            re = gsl_vector_complex_real(ecol.vector)
            im = gsl_vector_complex_imag(ecol.vector)
        for jr in range(N):
            gsl_vector_set(re.vector, jr, w.work5.data[0][w.work5.data[1] + jr * w.work5.stride])
            if complex_pair:
                gsl_vector_set(im.vector, jr, w.work6.data[0][w.work6.data[1] + jr * w.work6.stride])
                gsl_vector_set(re2.vector, jr, w.work5.data[0][w.work5.data[1] + jr * w.work5.stride])
                gsl_vector_set(im2.vector, jr, -w.work6.data[0][w.work6.data[1] + jr * w.work6.stride])
            else:
                gsl_vector_set(im.vector, jr, 0.0)
        xmax = 0.0
        if complex_pair:
            for j in range(N):
                xmax = xmax if xmax > abs(re.vector.data[0][re.vector.data[1] + j * re.vector.stride]) + abs(im.vector.data[0][im.vector.data[1] + j * im.vector.stride]) else abs(re.vector.data[0][re.vector.data[1] + j * re.vector.stride]) + abs(im.vector.data[0][im.vector.data[1] + j * im.vector.stride])
            else:
                j = max(0, N)
        else:
            for j in range(N):
                xmax = xmax if xmax > abs(re.vector.data[0][re.vector.data[1] + j * re.vector.stride]) else abs(re.vector.data[0][re.vector.data[1] + j * re.vector.stride])
            else:
                j = max(0, N)
        if xmax > 2.2250738585072014e-308:
            xscale = 1.0 / xmax if xmax else _fdiv(1.0, xmax)
            for j in range(N):
                gsl_vector_set(re.vector, j, re.vector.data[0][re.vector.data[1] + j * re.vector.stride] * xscale)
                if complex_pair:
                    gsl_vector_set(im.vector, j, im.vector.data[0][im.vector.data[1] + j * im.vector.stride] * xscale)
                    gsl_vector_set(re2.vector, j, re2.vector.data[0][re2.vector.data[1] + j * re2.vector.stride] * xscale)
                    gsl_vector_set(im2.vector, j, im2.vector.data[0][im2.vector.data[1] + j * im2.vector.stride] * xscale)
            else:
                j = max(0, N)
    return 0

def genv_normalize_eigenvectors(alpha, evec):
    N = evec.size1
    ai = [0.0, 0.0]
    vi = _gsl_vector_complex_view()
    re = _gsl_vector_view()
    im = _gsl_vector_view()
    for i in range(N):
        ai = gsl_vector_complex_get(alpha, i)
        vi = gsl_matrix_complex_column(evec, i)
        re = gsl_vector_complex_real(vi.vector)
        if ai[1] == 0.0:
            scale = _fdiv(1.0, gsl_blas_dnrm2(re.vector))
            gsl_blas_dscal(scale, re.vector)
        elif ai[1] > 0.0:
            im = gsl_vector_complex_imag(vi.vector)
            scale = _fdiv(1.0, gsl_hypot(gsl_blas_dnrm2(re.vector), gsl_blas_dnrm2(im.vector)))
            gsl_blas_zdscal(scale, vi.vector)
            vi = gsl_matrix_complex_column(evec, i + 1)
            gsl_blas_zdscal(scale, vi.vector)
from ..blas.blas import gsl_blas_dnrm2, gsl_blas_dscal, gsl_blas_zdscal
from ..eigen.gen import gsl_eigen_gen_QZ, gsl_eigen_gen_alloc, gsl_eigen_gen_free, gsl_eigen_gen_params
from .._err import gsl_error
from ..sys.hypot import gsl_hypot
from ..matrix.rowcol import gsl_matrix_complex_column
from ..matrix.matrix import gsl_matrix_complex_set, gsl_matrix_get
from ..matrix.submatrix import gsl_matrix_const_submatrix
from ..matrix.copy import gsl_matrix_memcpy
from ..eigen.schur import gsl_schur_gen_eigvals, gsl_schur_solve_equation, gsl_schur_solve_equation_z
from ..vector.init import gsl_vector_alloc, gsl_vector_free
from ..vector.vector import gsl_vector_complex_get, gsl_vector_get, gsl_vector_set
from ..vector.reim import gsl_vector_complex_imag, gsl_vector_complex_real
from ..vector.view import gsl_vector_complex_view_array, gsl_vector_view_array_with_stride
from ..vector.subvector import gsl_vector_subvector
