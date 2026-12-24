"""Translated from cblas/dtrsm.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv

def cblas_dtrsm(Order, Side, Uplo, TransA, Diag, M, N, alpha, A, lda, B, ldb):
    A_b, A_o = A or _N
    B_b, B_o = B or _N
    nonunit = Diag == 131
    pos = 0
    __dim = 0
    if Side == 141:
        __dim = M
    else:
        __dim = N
    if Order != 101 and Order != 102:
        pos = 1
    if Side != 141 and Side != 142:
        pos = 2
    if Uplo != 121 and Uplo != 122:
        pos = 3
    if (TransA != 111 and TransA != 112) and TransA != 113:
        pos = 4
    if Diag != 131 and Diag != 132:
        pos = 5
    if M < 0:
        pos = 6
    if N < 0:
        pos = 7
    if lda < (1 if 1 > __dim else __dim):
        pos = 10
    if Order == 101:
        if ldb < (1 if 1 > N else N):
            pos = 12
    elif ldb < (1 if 1 > M else M):
        pos = 12
    if pos:
        cblas_xerbla(pos, 'cblas/source_trsm_r.h', '')
    if Order == 101:
        n1 = M
        n2 = N
        side = Side
        uplo = Uplo
        trans = 112 if TransA == 113 else TransA
    else:
        n1 = N
        n2 = M
        side = 142 if Side == 141 else 141
        uplo = 122 if Uplo == 121 else 121
        trans = 112 if TransA == 113 else TransA
    if (side == 141 and uplo == 121) and trans == 111:
        if alpha != 1.0:
            for i in range(n1):
                for j in range(n2):
                    B_b[B_o + (ldb * i + j)] *= alpha
        for i in range(n1 - 1, -1, -1):
            if nonunit:
                Aii = A_b[A_o + (lda * i + i)]
                for j in range(n2):
                    B_b[B_o + (ldb * i + j)] = B_b[B_o + (ldb * i + j)] / Aii if Aii else _fdiv(B_b[B_o + (ldb * i + j)], Aii)
            for k in range(i):
                Aki = A_b[A_o + (k * lda + i)]
                for j in range(n2):
                    B_b[B_o + (ldb * k + j)] -= Aki * B_b[B_o + (ldb * i + j)]
    elif (side == 141 and uplo == 121) and trans == 112:
        if alpha != 1.0:
            for i in range(n1):
                for j in range(n2):
                    B_b[B_o + (ldb * i + j)] *= alpha
        for i in range(n1):
            if nonunit:
                Aii = A_b[A_o + (lda * i + i)]
                for j in range(n2):
                    B_b[B_o + (ldb * i + j)] = B_b[B_o + (ldb * i + j)] / Aii if Aii else _fdiv(B_b[B_o + (ldb * i + j)], Aii)
            for k in range(i + 1, n1):
                Aik = A_b[A_o + (i * lda + k)]
                for j in range(n2):
                    B_b[B_o + (ldb * k + j)] -= Aik * B_b[B_o + (ldb * i + j)]
    elif (side == 141 and uplo == 122) and trans == 111:
        if alpha != 1.0:
            for i in range(n1):
                for j in range(n2):
                    B_b[B_o + (ldb * i + j)] *= alpha
        for i in range(n1):
            if nonunit:
                Aii = A_b[A_o + (lda * i + i)]
                for j in range(n2):
                    B_b[B_o + (ldb * i + j)] = B_b[B_o + (ldb * i + j)] / Aii if Aii else _fdiv(B_b[B_o + (ldb * i + j)], Aii)
            for k in range(i + 1, n1):
                Aki = A_b[A_o + (k * lda + i)]
                for j in range(n2):
                    B_b[B_o + (ldb * k + j)] -= Aki * B_b[B_o + (ldb * i + j)]
    elif (side == 141 and uplo == 122) and trans == 112:
        if alpha != 1.0:
            for i in range(n1):
                for j in range(n2):
                    B_b[B_o + (ldb * i + j)] *= alpha
        for i in range(n1 - 1, -1, -1):
            if nonunit:
                Aii = A_b[A_o + (lda * i + i)]
                for j in range(n2):
                    B_b[B_o + (ldb * i + j)] = B_b[B_o + (ldb * i + j)] / Aii if Aii else _fdiv(B_b[B_o + (ldb * i + j)], Aii)
            for k in range(i):
                Aik = A_b[A_o + (i * lda + k)]
                for j in range(n2):
                    B_b[B_o + (ldb * k + j)] -= Aik * B_b[B_o + (ldb * i + j)]
    elif (side == 142 and uplo == 121) and trans == 111:
        if alpha != 1.0:
            for i in range(n1):
                for j in range(n2):
                    B_b[B_o + (ldb * i + j)] *= alpha
        for i in range(n1):
            for j in range(n2):
                if nonunit:
                    Ajj = A_b[A_o + (lda * j + j)]
                    B_b[B_o + (ldb * i + j)] = B_b[B_o + (ldb * i + j)] / Ajj if Ajj else _fdiv(B_b[B_o + (ldb * i + j)], Ajj)
                Bij = B_b[B_o + (ldb * i + j)]
                for k in range(j + 1, n2):
                    B_b[B_o + (ldb * i + k)] -= A_b[A_o + (j * lda + k)] * Bij
    elif (side == 142 and uplo == 121) and trans == 112:
        if alpha != 1.0:
            for i in range(n1):
                for j in range(n2):
                    B_b[B_o + (ldb * i + j)] *= alpha
        for i in range(n1):
            for j in range(n2 - 1, -1, -1):
                if nonunit:
                    Ajj = A_b[A_o + (lda * j + j)]
                    B_b[B_o + (ldb * i + j)] = B_b[B_o + (ldb * i + j)] / Ajj if Ajj else _fdiv(B_b[B_o + (ldb * i + j)], Ajj)
                Bij = B_b[B_o + (ldb * i + j)]
                for k in range(j):
                    B_b[B_o + (ldb * i + k)] -= A_b[A_o + (k * lda + j)] * Bij
    elif (side == 142 and uplo == 122) and trans == 111:
        if alpha != 1.0:
            for i in range(n1):
                for j in range(n2):
                    B_b[B_o + (ldb * i + j)] *= alpha
        for i in range(n1):
            for j in range(n2 - 1, -1, -1):
                if nonunit:
                    Ajj = A_b[A_o + (lda * j + j)]
                    B_b[B_o + (ldb * i + j)] = B_b[B_o + (ldb * i + j)] / Ajj if Ajj else _fdiv(B_b[B_o + (ldb * i + j)], Ajj)
                Bij = B_b[B_o + (ldb * i + j)]
                for k in range(j):
                    B_b[B_o + (ldb * i + k)] -= A_b[A_o + (j * lda + k)] * Bij
    elif (side == 142 and uplo == 122) and trans == 112:
        if alpha != 1.0:
            for i in range(n1):
                for j in range(n2):
                    B_b[B_o + (ldb * i + j)] *= alpha
        for i in range(n1):
            for j in range(n2):
                if nonunit:
                    Ajj = A_b[A_o + (lda * j + j)]
                    B_b[B_o + (ldb * i + j)] = B_b[B_o + (ldb * i + j)] / Ajj if Ajj else _fdiv(B_b[B_o + (ldb * i + j)], Ajj)
                Bij = B_b[B_o + (ldb * i + j)]
                for k in range(j + 1, n2):
                    B_b[B_o + (ldb * i + k)] -= A_b[A_o + (k * lda + j)] * Bij
    else:
        cblas_xerbla(0, 'cblas/source_trsm_r.h', 'unrecognized operation')
from .._err import cblas_xerbla
