#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

/*
 * ZUNMTR - Apply the unitary matrix Q produced by ZHETRD to a matrix C.
 * Multiplies C by Q or Q^H on the left or right.
 *
 * This reference implementation builds Q explicitly from the Householder
 * reflectors stored in the triangular part of A (output of ZHETRD).
 */
LAPACK_KERNEL FBR_EXPORT void zunmtr_(char *side, char *uplo, char *trans, int *m, int *n, double _Complex *a, int *lda,
                                      const double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work,
                                      int *lwork, int *info) {
    const int mv = *m;
    const int nv = *n;
    const int ldcv = *ldc;
    const int ldav = *lda;
    const int left = (side[0] == 'L' || side[0] == 'l');
    const int right = (side[0] == 'R' || side[0] == 'r');
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    const int lower = (uplo[0] == 'L' || uplo[0] == 'l');
    const int notrans = (trans[0] == 'N' || trans[0] == 'n');
    const int conjtrans = (trans[0] == 'C' || trans[0] == 'c');
    int nq = left ? mv : nv;
    int nw = left ? nv : mv;
    int min_work = 1;

    *info = 0;

    if (!left && !right) {
        *info = -1;
        return;
    }
    if (!upper && !lower) {
        *info = -2;
        return;
    }
    if (!notrans && !conjtrans) {
        *info = -3;
        return;
    }
    if (mv < 0) {
        *info = -4;
        return;
    }
    if (nv < 0) {
        *info = -5;
        return;
    }

    nq = left ? mv : nv;
    nw = left ? nv : mv;
    min_work = nw > 1 ? nw : 1;

    if (ldav < (nq > 1 ? nq : 1)) {
        *info = -7;
        return;
    }
    if (ldcv < (mv > 1 ? mv : 1)) {
        *info = -10;
        return;
    }
    if (*lwork != -1 && *lwork < min_work) {
        *info = -12;
        return;
    }

    work[0] = (double)min_work + 0.0 * _Complex_I;

    if (*lwork == -1) {
        return;
    }

    if (mv == 0 || nv == 0 || nq == 1) {
        return;
    }

    /* Build Q and the temporary result buffer internally so the routine
       honors the LAPACK workspace contract instead of requiring nq*nq+m*n. */
    const size_t q_size = (size_t)nq * (size_t)nq;
    const size_t temp_size = (size_t)mv * (size_t)nv;
    double _Complex *q = (double _Complex *)malloc(q_size * sizeof(*q));
    double _Complex *work2 = (double _Complex *)malloc(temp_size * sizeof(*work2));

    if (q == NULL || work2 == NULL) {
        free(q);
        free(work2);
        *info = -101;
        return;
    }

    /* Initialize Q to identity */
    for (int j = 0; j < nq; j++) {
        for (int i = 0; i < nq; i++) {
            q[(size_t)j * (size_t)nq + (size_t)i] =
                (i == j) ? (1.0 + 0.0 * _Complex_I) : (0.0 + 0.0 * _Complex_I);
        }
    }

    if (upper) {
        /* Reflectors stored above diagonal: A[0:j-1, j], j=1..nq-1 */
        for (int j = nq - 2; j >= 0; j--) {
            double _Complex tauj = tau[j];
            if (cabs(tauj) == 0.0) continue;
            int col = j + 1;
            /* Apply H(j): Q := (I - tau * v * v^H) * Q */
            for (int c2 = 0; c2 < nq; c2++) {
                /* w = v^H * Q[:,c2]; v[col]=1, v[0:col-1]=conj(A[0:col-1,col]) */
                double _Complex w = q[(size_t)c2 * (size_t)nq + (size_t)col];
                for (int l = 0; l < col; l++) {
                    w += conj(a[(size_t)col * (size_t)ldav + (size_t)l]) *
                         q[(size_t)c2 * (size_t)nq + (size_t)l];
                }
                w *= tauj;
                q[(size_t)c2 * (size_t)nq + (size_t)col] -= w;
                for (int l = 0; l < col; l++) {
                    q[(size_t)c2 * (size_t)nq + (size_t)l] -=
                        a[(size_t)col * (size_t)ldav + (size_t)l] * w;
                }
            }
        }
    } else {
        /* Reflectors stored below diagonal: A[j+1:nq-1, j], j=0..nq-2 */
        for (int j = 0; j < nq - 1; j++) {
            double _Complex tauj = tau[j];
            if (cabs(tauj) == 0.0) continue;
            int vstart = j + 1;
            for (int c2 = 0; c2 < nq; c2++) {
                double _Complex w = q[(size_t)c2 * (size_t)nq + (size_t)vstart];
                for (int l = vstart + 1; l < nq; l++) {
                    w += conj(a[(size_t)j * (size_t)ldav + (size_t)l]) *
                         q[(size_t)c2 * (size_t)nq + (size_t)l];
                }
                w *= tauj;
                q[(size_t)c2 * (size_t)nq + (size_t)vstart] -= w;
                for (int l = vstart + 1; l < nq; l++) {
                    q[(size_t)c2 * (size_t)nq + (size_t)l] -=
                        a[(size_t)j * (size_t)ldav + (size_t)l] * w;
                }
            }
        }
    }

    /* Multiply C := Q * C (left) or C * Q (right); Q^H uses conj(Q) col/row */
    if (left) {
        for (int j = 0; j < nv; j++) {
            for (int i = 0; i < mv; i++) {
                double _Complex sum = 0.0 + 0.0 * _Complex_I;
                for (int l = 0; l < mv; l++) {
                    double _Complex qel =
                        notrans ? q[(size_t)i + (size_t)l * (size_t)nq] : conj(q[(size_t)l + (size_t)i * (size_t)nq]);
                    sum += qel * c[(size_t)j * (size_t)ldcv + (size_t)l];
                }
                work2[(size_t)j * (size_t)mv + (size_t)i] = sum;
            }
        }
        for (int j = 0; j < nv; j++) {
            for (int i = 0; i < mv; i++) {
                c[(size_t)j * (size_t)ldcv + (size_t)i] =
                    work2[(size_t)j * (size_t)mv + (size_t)i];
            }
        }
    } else {
        for (int i = 0; i < mv; i++) {
            for (int j = 0; j < nv; j++) {
                double _Complex sum = 0.0 + 0.0 * _Complex_I;
                for (int l = 0; l < nv; l++) {
                    double _Complex qel =
                        notrans ? q[(size_t)l + (size_t)j * (size_t)nq] : conj(q[(size_t)j + (size_t)l * (size_t)nq]);
                    sum += c[(size_t)l * (size_t)ldcv + (size_t)i] * qel;
                }
                work2[(size_t)j * (size_t)mv + (size_t)i] = sum;
            }
        }
        for (int j = 0; j < nv; j++) {
            for (int i = 0; i < mv; i++) {
                c[(size_t)j * (size_t)ldcv + (size_t)i] =
                    work2[(size_t)j * (size_t)mv + (size_t)i];
            }
        }
    }

    free(q);
    free(work2);
}
