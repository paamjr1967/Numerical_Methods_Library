"""Translated from eigen/nonsymmv.c of the GNU Scientific Library 2.9.
Copyright (C) 2006 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _sqrt
from .._types import _gsl_matrix_view, _gsl_vector_complex_view, _gsl_vector_view, gsl_eigen_nonsymmv_workspace, gsl_matrix

def gsl_eigen_nonsymmv_alloc(n):
    if n == 0:
        gsl_error('matrix dimension must be positive integer', 4)
        return None
    w = gsl_eigen_nonsymmv_workspace()
    if w is None:
        gsl_error('failed to allocate space for workspace', 8)
        return None
    w.size = n
    w.Z = None
    w.nonsymm_workspace_p = gsl_eigen_nonsymm_alloc(n)
    if w.nonsymm_workspace_p is None:
        gsl_eigen_nonsymmv_free(w)
        gsl_error('failed to allocate space for nonsymm workspace', 8)
        return None
    gsl_eigen_nonsymm_params(1, 0, w.nonsymm_workspace_p)
    w.work = gsl_vector_alloc(n)
    w.work2 = gsl_vector_alloc(n)
    w.work3 = gsl_vector_alloc(n)
    if (w.work is None or w.work2 is None) or w.work3 is None:
        gsl_eigen_nonsymmv_free(w)
        gsl_error('failed to allocate space for nonsymmv additional workspace', 8)
        return None
    return w

def gsl_eigen_nonsymmv_free(w):
    if not w is not None:
        return
    if w.nonsymm_workspace_p is not None:
        gsl_eigen_nonsymm_free(w.nonsymm_workspace_p)
    if w.work is not None:
        gsl_vector_free(w.work)
    if w.work2 is not None:
        gsl_vector_free(w.work2)
    if w.work3 is not None:
        gsl_vector_free(w.work3)

def gsl_eigen_nonsymmv_params(balance, w):
    gsl_eigen_nonsymm_params(1, balance, w.nonsymm_workspace_p)

def gsl_eigen_nonsymmv(A, eval, evec, w):
    N = A.size1
    if N != A.size2:
        gsl_error('matrix must be square to compute eigenvalues', 20)
        return 20
    elif eval.size != N:
        gsl_error('eigenvalue vector must match matrix size', 19)
        return 19
    elif evec.size1 != evec.size2:
        gsl_error('eigenvector matrix must be square', 20)
        return 20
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
        s = gsl_eigen_nonsymm_Z(A, eval, Z, w.nonsymm_workspace_p)
        if w.Z is not None:
            gsl_matrix_memcpy(w.Z, Z)
        if s == 0:
            nonsymmv_get_right_eigenvectors(A, Z, eval, evec, w)
            nonsymmv_normalize_eigenvectors(eval, evec)
        return s

def gsl_eigen_nonsymmv_Z(A, eval, evec, Z, w):
    if A.size1 != A.size2:
        gsl_error('matrix must be square to compute eigenvalues/eigenvectors', 20)
        return 20
    elif eval.size != A.size1:
        gsl_error('eigenvalue vector must match matrix size', 19)
        return 19
    elif evec.size1 != evec.size2:
        gsl_error('eigenvector matrix must be square', 20)
        return 20
    elif evec.size1 != A.size1:
        gsl_error('eigenvector matrix has wrong size', 19)
        return 19
    elif Z.size1 != Z.size2 or Z.size1 != A.size1:
        gsl_error('Z matrix has wrong dimensions', 19)
        return 19
    else:
        w.Z = Z
        s = gsl_eigen_nonsymmv(A, eval, evec, w)
        w.Z = None
        return s

def nonsymmv_get_right_eigenvectors(T, Z, eval, evec, w):
    N = T.size1
    smlnum = 2.2250738585072014e-308 * N / 2.220446049250313e-16
    bignum = 0.9999999999999998 / smlnum if smlnum else _fdiv(0.9999999999999998, smlnum)
    lambda_ = [0.0, 0.0]
    Tv = _gsl_matrix_view()
    Zv = _gsl_matrix_view()
    y = _gsl_vector_view()
    y2 = _gsl_vector_view()
    ev = _gsl_vector_view()
    ev2 = _gsl_vector_view()
    dat = [0.0] * 4
    dat_X = [0.0] * 4
    scale = [0.0]
    xnorm = [0.0]
    ecol = _gsl_vector_complex_view()
    ecol2 = _gsl_vector_complex_view()
    gsl_vector_set(w.work3, 0, 0.0)
    for ju in range(1, N):
        gsl_vector_set(w.work3, ju, 0.0)
        for iu in range(ju):
            gsl_vector_set(w.work3, ju, w.work3.data[0][w.work3.data[1] + ju * w.work3.stride] + abs(T.data[0][T.data[1] + iu * T.tda + ju]))
        else:
            iu = max(0, ju)
    i = N - 1
    while i >= 0:
        iu = i & 18446744073709551615
        lambda_re = T.data[0][T.data[1] + iu * T.tda + iu]
        if iu != 0 and T.data[0][T.data[1] + iu * T.tda + (iu - 1 & 18446744073709551615)] != 0.0:
            lambda_im = _sqrt(abs(T.data[0][T.data[1] + iu * T.tda + (iu - 1 & 18446744073709551615)])) * _sqrt(abs(T.data[0][T.data[1] + (iu - 1 & 18446744073709551615) * T.tda + iu]))
        else:
            lambda_im = 0.0
        lambda_[0] = lambda_re
        lambda_[1] = lambda_im
        smin = 2.220446049250313e-16 * (abs(lambda_re) + abs(lambda_im)) if 2.220446049250313e-16 * (abs(lambda_re) + abs(lambda_im)) > smlnum else smlnum
        smin = smin if smin > 4.450147717014403e-308 else 4.450147717014403e-308
        if lambda_im == 0.0:
            bv = _gsl_vector_view()
            xv = _gsl_vector_view()
            gsl_vector_complex_set(eval, iu, lambda_)
            for k in range(i):
                gsl_vector_set(w.work, k & 18446744073709551615, -T.data[0][T.data[1] + (k & 18446744073709551615) * T.tda + iu])
            gsl_vector_set(w.work, iu, 1.0)
            l = i - 1
            while l >= 0:
                lu = l & 18446744073709551615
                if lu == 0:
                    complex_pair = 0
                else:
                    complex_pair = T.data[0][T.data[1] + lu * T.tda + (lu - 1 & 18446744073709551615)] != 0.0
                if not complex_pair:
                    Tv = gsl_matrix_submatrix(T, lu, lu, 1, 1)
                    bv = gsl_vector_view_array((dat, 0), 1)
                    gsl_vector_set(bv.vector, 0, w.work.data[0][w.work.data[1] + lu * w.work.stride])
                    xv = gsl_vector_view_array((dat_X, 0), 1)
                    gsl_schur_solve_equation(1.0, Tv.matrix, lambda_re, 1.0, 1.0, bv.vector, xv.vector, (scale, 0), (xnorm, 0), smin)
                    x = xv.vector.data[0][xv.vector.data[1] + 0 * xv.vector.stride]
                    if xnorm[0] > 1.0:
                        if w.work3.data[0][w.work3.data[1] + lu * w.work3.stride] > (bignum / xnorm[0] if xnorm[0] else _fdiv(bignum, xnorm[0])):
                            x = x / xnorm[0] if xnorm[0] else _fdiv(x, xnorm[0])
                            scale[0] = scale[0] / xnorm[0] if xnorm[0] else _fdiv(scale[0], xnorm[0])
                    if scale[0] != 1.0:
                        wv = _gsl_vector_view()
                        wv = gsl_vector_subvector(w.work, 0, iu + 1)
                        gsl_blas_dscal(scale[0], wv.vector)
                    gsl_vector_set(w.work, lu, x)
                    if lu > 0:
                        v1 = _gsl_vector_view()
                        v2 = _gsl_vector_view()
                        v1 = gsl_matrix_subcolumn(T, lu, 0, lu)
                        v2 = gsl_vector_subvector(w.work, 0, lu)
                        gsl_blas_daxpy(-x, v1.vector, v2.vector)
                else:
                    Tv = gsl_matrix_submatrix(T, lu - 1 & 18446744073709551615, lu - 1 & 18446744073709551615, 2, 2)
                    bv = gsl_vector_view_array((dat, 0), 2)
                    gsl_vector_set(bv.vector, 0, w.work.data[0][w.work.data[1] + (lu - 1 & 18446744073709551615) * w.work.stride])
                    gsl_vector_set(bv.vector, 1, w.work.data[0][w.work.data[1] + lu * w.work.stride])
                    xv = gsl_vector_view_array((dat_X, 0), 2)
                    gsl_schur_solve_equation(1.0, Tv.matrix, lambda_re, 1.0, 1.0, bv.vector, xv.vector, (scale, 0), (xnorm, 0), smin)
                    x11 = xv.vector.data[0][xv.vector.data[1] + 0 * xv.vector.stride]
                    x21 = xv.vector.data[0][xv.vector.data[1] + 1 * xv.vector.stride]
                    if xnorm[0] > 1.0:
                        beta = w.work3.data[0][w.work3.data[1] + (lu - 1 & 18446744073709551615) * w.work3.stride] if w.work3.data[0][w.work3.data[1] + (lu - 1 & 18446744073709551615) * w.work3.stride] > w.work3.data[0][w.work3.data[1] + lu * w.work3.stride] else w.work3.data[0][w.work3.data[1] + lu * w.work3.stride]
                        if beta > (bignum / xnorm[0] if xnorm[0] else _fdiv(bignum, xnorm[0])):
                            x11 = x11 / xnorm[0] if xnorm[0] else _fdiv(x11, xnorm[0])
                            x21 = x21 / xnorm[0] if xnorm[0] else _fdiv(x21, xnorm[0])
                            scale[0] = scale[0] / xnorm[0] if xnorm[0] else _fdiv(scale[0], xnorm[0])
                    if scale[0] != 1.0:
                        wv = _gsl_vector_view()
                        wv = gsl_vector_subvector(w.work, 0, iu + 1)
                        gsl_blas_dscal(scale[0], wv.vector)
                    gsl_vector_set(w.work, lu - 1 & 18446744073709551615, x11)
                    gsl_vector_set(w.work, lu, x21)
                    if lu > 1:
                        v1 = _gsl_vector_view()
                        v2 = _gsl_vector_view()
                        v1 = gsl_matrix_subcolumn(T, lu - 1 & 18446744073709551615, 0, lu - 1 & 18446744073709551615)
                        v2 = gsl_vector_subvector(w.work, 0, lu - 1 & 18446744073709551615)
                        gsl_blas_daxpy(-x11, v1.vector, v2.vector)
                        v1 = gsl_matrix_subcolumn(T, lu, 0, lu - 1 & 18446744073709551615)
                        gsl_blas_daxpy(-x21, v1.vector, v2.vector)
                    l -= 1
                l -= 1
            ecol = gsl_matrix_complex_column(evec, iu)
            y = gsl_matrix_column(Z, iu)
            if iu > 0:
                x_1 = _gsl_vector_view()
                Zv = gsl_matrix_submatrix(Z, 0, 0, N, iu)
                x_1 = gsl_vector_subvector(w.work, 0, iu)
                gsl_blas_dgemv(111, 1.0, Zv.matrix, x_1.vector, w.work.data[0][w.work.data[1] + iu * w.work.stride], y.vector)
            ev = gsl_vector_complex_real(ecol.vector)
            ev2 = gsl_vector_complex_imag(ecol.vector)
            scale[0] = 0.0
            for ii in range(N):
                a = y.vector.data[0][y.vector.data[1] + ii * y.vector.stride]
                gsl_vector_set(ev.vector, ii, a)
                gsl_vector_set(ev2.vector, ii, 0.0)
                if abs(a) > scale[0]:
                    scale[0] = abs(a)
            if scale[0] != 0.0:
                scale[0] = 1.0 / scale[0] if scale[0] else _fdiv(1.0, scale[0])
            gsl_blas_dscal(scale[0], ev.vector)
        else:
            bv_1 = _gsl_vector_complex_view()
            xv_1 = _gsl_vector_complex_view()
            lambda2 = [0.0, 0.0]
            lambda2[0] = lambda_[0]
            lambda2[1] = -lambda_[1]
            gsl_vector_complex_set(eval, iu - 1 & 18446744073709551615, lambda_)
            gsl_vector_complex_set(eval, iu, lambda2)
            if abs(T.data[0][T.data[1] + (iu - 1 & 18446744073709551615) * T.tda + iu]) >= abs(T.data[0][T.data[1] + iu * T.tda + (iu - 1 & 18446744073709551615)]):
                gsl_vector_set(w.work, iu - 1 & 18446744073709551615, 1.0)
                gsl_vector_set(w.work2, iu, _fdiv(lambda_im, T.data[0][T.data[1] + (iu - 1 & 18446744073709551615) * T.tda + iu]))
            else:
                gsl_vector_set(w.work, iu - 1 & 18446744073709551615, _fdiv(-lambda_im, T.data[0][T.data[1] + iu * T.tda + (iu - 1 & 18446744073709551615)]))
                gsl_vector_set(w.work2, iu, 1.0)
            gsl_vector_set(w.work, iu, 0.0)
            gsl_vector_set(w.work2, iu - 1 & 18446744073709551615, 0.0)
            for k_1 in range(iu - 1 & 18446744073709551615):
                gsl_vector_set(w.work, k_1, -w.work.data[0][w.work.data[1] + (iu - 1 & 18446744073709551615) * w.work.stride] * T.data[0][T.data[1] + k_1 * T.tda + (iu - 1 & 18446744073709551615)])
                gsl_vector_set(w.work2, k_1, -w.work2.data[0][w.work2.data[1] + iu * w.work2.stride] * T.data[0][T.data[1] + k_1 * T.tda + iu])
            l = i - 2
            while l >= 0:
                lu = l & 18446744073709551615
                if lu == 0:
                    complex_pair = 0
                else:
                    complex_pair = T.data[0][T.data[1] + lu * T.tda + (lu - 1 & 18446744073709551615)] != 0.0
                if not complex_pair:
                    bval = [0.0, 0.0]
                    x_2 = [0.0, 0.0]
                    Tv = gsl_matrix_submatrix(T, lu, lu, 1, 1)
                    bv_1 = gsl_vector_complex_view_array((dat, 0), 1)
                    xv_1 = gsl_vector_complex_view_array((dat_X, 0), 1)
                    bval[0] = w.work.data[0][w.work.data[1] + lu * w.work.stride]
                    bval[1] = w.work2.data[0][w.work2.data[1] + lu * w.work2.stride]
                    gsl_vector_complex_set(bv_1.vector, 0, bval)
                    gsl_schur_solve_equation_z(1.0, Tv.matrix, (lambda_, 0), 1.0, 1.0, bv_1.vector, xv_1.vector, (scale, 0), (xnorm, 0), smin)
                    if xnorm[0] > 1.0:
                        if w.work3.data[0][w.work3.data[1] + lu * w.work3.stride] > (bignum / xnorm[0] if xnorm[0] else _fdiv(bignum, xnorm[0])):
                            gsl_blas_zdscal(1.0 / xnorm[0] if xnorm[0] else _fdiv(1.0, xnorm[0]), xv_1.vector)
                            scale[0] = scale[0] / xnorm[0] if xnorm[0] else _fdiv(scale[0], xnorm[0])
                    if scale[0] != 1.0:
                        wv = _gsl_vector_view()
                        wv = gsl_vector_subvector(w.work, 0, iu + 1)
                        gsl_blas_dscal(scale[0], wv.vector)
                        wv = gsl_vector_subvector(w.work2, 0, iu + 1)
                        gsl_blas_dscal(scale[0], wv.vector)
                    x_2 = gsl_vector_complex_get(xv_1.vector, 0)
                    gsl_vector_set(w.work, lu, x_2[0])
                    gsl_vector_set(w.work2, lu, x_2[1])
                    if lu > 0:
                        v1 = _gsl_vector_view()
                        v2 = _gsl_vector_view()
                        v1 = gsl_matrix_subcolumn(T, lu, 0, lu)
                        v2 = gsl_vector_subvector(w.work, 0, lu)
                        gsl_blas_daxpy(-x_2[0], v1.vector, v2.vector)
                        v2 = gsl_vector_subvector(w.work2, 0, lu)
                        gsl_blas_daxpy(-x_2[1], v1.vector, v2.vector)
                else:
                    b1 = [0.0, 0.0]
                    b2 = [0.0, 0.0]
                    x1 = [0.0, 0.0]
                    x2 = [0.0, 0.0]
                    Tv = gsl_matrix_submatrix(T, lu - 1 & 18446744073709551615, lu - 1 & 18446744073709551615, 2, 2)
                    bv_1 = gsl_vector_complex_view_array((dat, 0), 2)
                    xv_1 = gsl_vector_complex_view_array((dat_X, 0), 2)
                    b1[0] = w.work.data[0][w.work.data[1] + (lu - 1 & 18446744073709551615) * w.work.stride]
                    b1[1] = w.work2.data[0][w.work2.data[1] + (lu - 1 & 18446744073709551615) * w.work2.stride]
                    b2[0] = w.work.data[0][w.work.data[1] + lu * w.work.stride]
                    b2[1] = w.work2.data[0][w.work2.data[1] + lu * w.work2.stride]
                    gsl_vector_complex_set(bv_1.vector, 0, b1)
                    gsl_vector_complex_set(bv_1.vector, 1, b2)
                    gsl_schur_solve_equation_z(1.0, Tv.matrix, (lambda_, 0), 1.0, 1.0, bv_1.vector, xv_1.vector, (scale, 0), (xnorm, 0), smin)
                    x1 = gsl_vector_complex_get(xv_1.vector, 0)
                    x2 = gsl_vector_complex_get(xv_1.vector, 1)
                    if xnorm[0] > 1.0:
                        beta = w.work3.data[0][w.work3.data[1] + (lu - 1 & 18446744073709551615) * w.work3.stride] if w.work3.data[0][w.work3.data[1] + (lu - 1 & 18446744073709551615) * w.work3.stride] > w.work3.data[0][w.work3.data[1] + lu * w.work3.stride] else w.work3.data[0][w.work3.data[1] + lu * w.work3.stride]
                        if beta > (bignum / xnorm[0] if xnorm[0] else _fdiv(bignum, xnorm[0])):
                            gsl_blas_zdscal(1.0 / xnorm[0] if xnorm[0] else _fdiv(1.0, xnorm[0]), xv_1.vector)
                            scale[0] = scale[0] / xnorm[0] if xnorm[0] else _fdiv(scale[0], xnorm[0])
                    if scale[0] != 1.0:
                        wv = _gsl_vector_view()
                        wv = gsl_vector_subvector(w.work, 0, iu + 1)
                        gsl_blas_dscal(scale[0], wv.vector)
                        wv = gsl_vector_subvector(w.work2, 0, iu + 1)
                        gsl_blas_dscal(scale[0], wv.vector)
                    gsl_vector_set(w.work, lu - 1 & 18446744073709551615, x1[0])
                    gsl_vector_set(w.work, lu, x2[0])
                    gsl_vector_set(w.work2, lu - 1 & 18446744073709551615, x1[1])
                    gsl_vector_set(w.work2, lu, x2[1])
                    if lu > 1:
                        v1 = _gsl_vector_view()
                        v2 = _gsl_vector_view()
                        v3 = _gsl_vector_view()
                        v4 = _gsl_vector_view()
                        v1 = gsl_matrix_subcolumn(T, lu - 1 & 18446744073709551615, 0, lu - 1 & 18446744073709551615)
                        v4 = gsl_matrix_subcolumn(T, lu, 0, lu - 1 & 18446744073709551615)
                        v2 = gsl_vector_subvector(w.work, 0, lu - 1 & 18446744073709551615)
                        v3 = gsl_vector_subvector(w.work2, 0, lu - 1 & 18446744073709551615)
                        gsl_blas_daxpy(-x1[0], v1.vector, v2.vector)
                        gsl_blas_daxpy(-x2[0], v4.vector, v2.vector)
                        gsl_blas_daxpy(-x1[1], v1.vector, v3.vector)
                        gsl_blas_daxpy(-x2[1], v4.vector, v3.vector)
                    l -= 1
                l -= 1
            y = gsl_matrix_column(Z, iu - 1 & 18446744073709551615)
            y2 = gsl_matrix_column(Z, iu)
            if iu > 1:
                x_1 = _gsl_vector_view()
                Zv = gsl_matrix_submatrix(Z, 0, 0, N, iu - 1 & 18446744073709551615)
                x_1 = gsl_vector_subvector(w.work, 0, iu - 1 & 18446744073709551615)
                gsl_blas_dgemv(111, 1.0, Zv.matrix, x_1.vector, w.work.data[0][w.work.data[1] + (iu - 1 & 18446744073709551615) * w.work.stride], y.vector)
                x_1 = gsl_vector_subvector(w.work2, 0, iu - 1 & 18446744073709551615)
                gsl_blas_dgemv(111, 1.0, Zv.matrix, x_1.vector, w.work2.data[0][w.work2.data[1] + iu * w.work2.stride], y2.vector)
            else:
                gsl_blas_dscal(w.work.data[0][w.work.data[1] + (iu - 1 & 18446744073709551615) * w.work.stride], y.vector)
                gsl_blas_dscal(w.work2.data[0][w.work2.data[1] + iu * w.work2.stride], y2.vector)
            ecol = gsl_matrix_complex_column(evec, iu - 1 & 18446744073709551615)
            ecol2 = gsl_matrix_complex_column(evec, iu)
            ev = gsl_vector_complex_imag(ecol.vector)
            ev2 = gsl_vector_complex_imag(ecol2.vector)
            scale[0] = 0.0
            for ii in range(N):
                a = y2.vector.data[0][y2.vector.data[1] + ii * y2.vector.stride]
                scale[0] = scale[0] if scale[0] > abs(a) + abs(y.vector.data[0][y.vector.data[1] + ii * y.vector.stride]) else abs(a) + abs(y.vector.data[0][y.vector.data[1] + ii * y.vector.stride])
                gsl_vector_set(ev.vector, ii, a)
                gsl_vector_set(ev2.vector, ii, -a)
            ev = gsl_vector_complex_real(ecol.vector)
            ev2 = gsl_vector_complex_real(ecol2.vector)
            for ii in range(N):
                a = y.vector.data[0][y.vector.data[1] + ii * y.vector.stride]
                gsl_vector_set(ev.vector, ii, a)
                gsl_vector_set(ev2.vector, ii, a)
            if scale[0] != 0.0:
                scale[0] = 1.0 / scale[0] if scale[0] else _fdiv(1.0, scale[0])
            gsl_blas_zdscal(scale[0], ecol.vector)
            gsl_blas_zdscal(scale[0], ecol2.vector)
            i -= 1
        i -= 1

def nonsymmv_normalize_eigenvectors(eval, evec):
    N = evec.size1
    ei = [0.0, 0.0]
    vi = _gsl_vector_complex_view()
    re = _gsl_vector_view()
    im = _gsl_vector_view()
    for i in range(N):
        ei = gsl_vector_complex_get(eval, i)
        vi = gsl_matrix_complex_column(evec, i)
        re = gsl_vector_complex_real(vi.vector)
        if ei[1] == 0.0:
            scale = _fdiv(1.0, gsl_blas_dnrm2(re.vector))
            gsl_blas_dscal(scale, re.vector)
        elif ei[1] > 0.0:
            im = gsl_vector_complex_imag(vi.vector)
            scale = _fdiv(1.0, gsl_hypot(gsl_blas_dnrm2(re.vector), gsl_blas_dnrm2(im.vector)))
            gsl_blas_zdscal(scale, vi.vector)
            vi = gsl_matrix_complex_column(evec, i + 1)
            gsl_blas_zdscal(scale, vi.vector)
from ..blas.blas import gsl_blas_daxpy, gsl_blas_dgemv, gsl_blas_dnrm2, gsl_blas_dscal, gsl_blas_zdscal
from ..eigen.nonsymm import gsl_eigen_nonsymm_Z, gsl_eigen_nonsymm_alloc, gsl_eigen_nonsymm_free, gsl_eigen_nonsymm_params
from .._err import gsl_error
from ..sys.hypot import gsl_hypot
from ..matrix.rowcol import gsl_matrix_column, gsl_matrix_complex_column, gsl_matrix_subcolumn
from ..matrix.matrix import gsl_matrix_get
from ..matrix.copy import gsl_matrix_memcpy
from ..matrix.submatrix import gsl_matrix_submatrix
from ..eigen.schur import gsl_schur_solve_equation, gsl_schur_solve_equation_z
from ..vector.init import gsl_vector_alloc, gsl_vector_free
from ..vector.vector import gsl_vector_complex_get, gsl_vector_complex_set, gsl_vector_get, gsl_vector_set
from ..vector.reim import gsl_vector_complex_imag, gsl_vector_complex_real
from ..vector.view import gsl_vector_complex_view_array, gsl_vector_view_array
from ..vector.subvector import gsl_vector_subvector
