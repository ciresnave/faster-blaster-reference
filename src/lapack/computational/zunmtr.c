#include <blas_reference.h>
#include <math.h>

/*
 * ZUNMTR - Apply the unitary matrix Q produced by ZHETRD to a matrix C.
 * Multiplies C by Q or Q^H on the left or right.
 *
 * This reference implementation builds Q explicitly from the Householder
 * reflectors stored in the triangular part of A (output of ZHETRD).
 */
LAPACK_KERNEL FBR_EXPORT void zunmtr_(char *side, char *uplo, char *trans,
                                       int *m, int *n, double _Complex *a,
                                       int *lda, double _Complex *tau,
                                       double _Complex *c, int *ldc,
                                       double _Complex *work, int *lwork,
                                       int *info) {
    const int mv    = *m;
    const int nv    = *n;
    const int ldcv  = *ldc;
    const int ldav  = *lda;
    const int left  = (side[0] == 'L' || side[0] == 'l');
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    const int notrans = (trans[0] == 'N' || trans[0] == 'n');
    const int nq    = left ? mv : nv;
    *info = 0;

    if (*lwork == -1) {
        work[0] = (double _Complex)((size_t)nq * (size_t)nq + (size_t)mv * (size_t)nv);
        return;
    }

    if (mv == 0 || nv == 0) return;

    /* Build Q in work[0 .. nq*nq-1] */
    double _Complex *q     = work;
    double _Complex *work2 = work + (size_t)nq * (size_t)nq;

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
                    double _Complex qel = notrans ?
                        q[(size_t)i * (size_t)nq + (size_t)l] :
                        conj(q[(size_t)l * (size_t)nq + (size_t)i]);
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
                    double _Complex qel = notrans ?
                        q[(size_t)l * (size_t)nq + (size_t)j] :
                        conj(q[(size_t)j * (size_t)nq + (size_t)l]);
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
    (void)lwork;
}
