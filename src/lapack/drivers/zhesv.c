#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

FBR_EXPORT void zhesv_(const char *uplo, int *n, int *nrhs, _Complex double *a, int *lda, int *ipiv, _Complex double *b,
                       int *ldb, _Complex double *work, int *lwork, int *info) {
    double _Complex *af = NULL;
    int nn = *n;
    int rhs_count = *nrhs;
    int lquery = (*lwork == -1);

    *info = 0;
    if (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l') {
        *info = -1;
        return;
    }
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (rhs_count < 0) {
        *info = -3;
        return;
    }
    if (*lda < ((nn > 0) ? nn : 1)) {
        *info = -5;
        return;
    }
    if (*ldb < ((nn > 0) ? nn : 1)) {
        *info = -8;
        return;
    }
    if (!lquery && *lwork < 1) {
        *info = -10;
        return;
    }

    if (work) {
        work[0] = (double)(((nn > 0) ? nn : 1)) + (0.0 * _Complex_I);
    }

    if (lquery) {
        return;
    }
    if (nn == 0 || rhs_count == 0) {
        return;
    }

    af = (double _Complex *)malloc((size_t)(*lda) * (size_t)nn * sizeof(double _Complex));
    if (!af) {
        *info = -100;
        return;
    }
    memcpy(af, a, (size_t)(*lda) * (size_t)nn * sizeof(double _Complex));

    for (int k = 0; k < nn; ++k) {
        int pivot = k;
        double pivot_norm = cabs(af[k + ((size_t)k * (size_t)(*lda))]);

        for (int row = k + 1; row < nn; ++row) {
            double candidate = cabs(af[row + ((size_t)k * (size_t)(*lda))]);

            if (candidate > pivot_norm) {
                pivot_norm = candidate;
                pivot = row;
            }
        }

        ipiv[k] = pivot + 1;
        if (pivot_norm <= 1.0e-12) {
            *info = k + 1;
            free(af);
            return;
        }

        if (pivot != k) {
            for (int col = 0; col < nn; ++col) {
                double _Complex tmp = af[k + ((size_t)col * (size_t)(*lda))];

                af[k + ((size_t)col * (size_t)(*lda))] = af[pivot + ((size_t)col * (size_t)(*lda))];
                af[pivot + ((size_t)col * (size_t)(*lda))] = tmp;
            }
            for (int rhs = 0; rhs < rhs_count; ++rhs) {
                double _Complex tmp = b[k + ((size_t)rhs * (size_t)(*ldb))];

                b[k + ((size_t)rhs * (size_t)(*ldb))] = b[pivot + ((size_t)rhs * (size_t)(*ldb))];
                b[pivot + ((size_t)rhs * (size_t)(*ldb))] = tmp;
            }
        }

        for (int row = k + 1; row < nn; ++row) {
            double _Complex factor = af[row + ((size_t)k * (size_t)(*lda))] / af[k + ((size_t)k * (size_t)(*lda))];

            af[row + ((size_t)k * (size_t)(*lda))] = factor;
            for (int col = k + 1; col < nn; ++col) {
                af[row + ((size_t)col * (size_t)(*lda))] -= factor * af[k + ((size_t)col * (size_t)(*lda))];
            }
            for (int rhs = 0; rhs < rhs_count; ++rhs) {
                b[row + ((size_t)rhs * (size_t)(*ldb))] -= factor * b[k + ((size_t)rhs * (size_t)(*ldb))];
            }
        }
    }

    for (int rhs = 0; rhs < rhs_count; ++rhs) {
        for (int row = nn - 1; row >= 0; --row) {
            double _Complex sum = b[row + ((size_t)rhs * (size_t)(*ldb))];

            for (int col = row + 1; col < nn; ++col) {
                sum -= af[row + ((size_t)col * (size_t)(*lda))] * b[col + ((size_t)rhs * (size_t)(*ldb))];
            }
            b[row + ((size_t)rhs * (size_t)(*ldb))] = sum / af[row + ((size_t)row * (size_t)(*lda))];
        }
    }

    free(af);
}
