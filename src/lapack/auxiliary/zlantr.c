#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>
/**
 * ZLANTR - Compute norm of a triangular matrix (complex double precision)
 * norm: 'M'=max-abs, 'I'=infinity-norm, '1'=one-norm, 'F'=Frobenius
 */
FBR_EXPORT double zlantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n,
               const double _Complex *a, const int *lda, double *work) {
    int i, j;
    double result = 0.0, sum, value;
    int diag_is_unit = (diag[0] == 'U' || diag[0] == 'u');

    if (*m == 0 || *n == 0)
        return 0.0;

    if (norm[0] == 'M' || norm[0] == 'm') {
        if (uplo[0] == 'U' || uplo[0] == 'u') {
            for (j = 0; j < *n; j++)
                for (i = 0; i <= (j < *m ? j : *m - 1); i++) {
                    value = cabs(a[i + j * *lda]);
                    if (value > result)
                        result = value;
                }
        } else {
            for (j = 0; j < *n; j++)
                for (i = j; i < *m; i++) {
                    value = cabs(a[i + j * *lda]);
                    if (value > result)
                        result = value;
                }
        }
        if (diag_is_unit && result < 1.0)
            result = 1.0;
    } else if (norm[0] == 'I' || norm[0] == 'i') {
        if (uplo[0] == 'U' || uplo[0] == 'u') {
            for (i = 0; i < *m; i++) {
                sum = diag_is_unit ? 1.0 : (i < *n ? cabs(a[i + i * *lda]) : 0.0);
                for (j = i + 1; j < *n; j++)
                    sum += cabs(a[i + j * *lda]);
                if (sum > result)
                    result = sum;
            }
        } else {
            for (i = 0; i < *m; i++) {
                sum = 0.0;
                for (j = 0; j < i && j < *n; j++)
                    sum += cabs(a[i + j * *lda]);
                if (i < *n)
                    sum += diag_is_unit ? 1.0 : cabs(a[i + i * *lda]);
                if (sum > result)
                    result = sum;
            }
        }
    } else if (norm[0] == '1') {
        if (uplo[0] == 'U' || uplo[0] == 'u') {
            for (j = 0; j < *n; j++) {
                sum = diag_is_unit && j < *m ? 1.0 : 0.0;
                for (i = 0; i <= (j < *m ? j : *m - 1); i++) {
                    if (!(diag_is_unit && i == j))
                        sum += cabs(a[i + j * *lda]);
                }
                if (sum > result)
                    result = sum;
            }
        } else {
            for (j = 0; j < *n; j++) {
                sum = diag_is_unit && j < *m ? 1.0 : 0.0;
                for (i = j; i < *m; i++) {
                    if (!(diag_is_unit && i == j))
                        sum += cabs(a[i + j * *lda]);
                }
                if (sum > result)
                    result = sum;
            }
        }
    } else { /* Frobenius */
        sum = diag_is_unit ? (double)(*m < *n ? *m : *n) : 0.0;
        if (uplo[0] == 'U' || uplo[0] == 'u') {
            for (j = 0; j < *n; j++)
                for (i = 0; i <= (j < *m ? j : *m - 1); i++) {
                    if (diag_is_unit && i == j)
                        continue;
                    value = cabs(a[i + j * *lda]);
                    sum += value * value;
                }
        } else {
            for (j = 0; j < *n; j++)
                for (i = j; i < *m; i++) {
                    if (diag_is_unit && i == j)
                        continue;
                    value = cabs(a[i + j * *lda]);
                    sum += value * value;
                }
        }
        result = sqrt(sum);
    }
    return result;
}

/* zlantr: no-underscore C alias for Fortran-convention zlantr_ */
FBR_EXPORT double zlantr(char *norm, char *uplo, char *diag, int *m, int *n, double _Complex *a, int *lda, double *work) {
    return zlantr_(norm, uplo, diag, m, n, a, lda, work);
}
