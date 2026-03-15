#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
#include <math.h>
/**
 * SLANTR - Compute norm of a triangular matrix (single precision)
 * norm: 'M'=max-abs, 'I'=infinity-norm, '1'=one-norm, 'F'=Frobenius
 * uplo: 'U'=upper, 'L'=lower; diag: 'U'=unit, 'N'=non-unit
 */
FBR_EXPORT float slantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n, const float *a,
              const int *lda, float *work) {
    int i, j;
    float result = 0.0f, sum, value;
    int diag_is_unit = (diag[0] == 'U' || diag[0] == 'u');

    if (*m == 0 || *n == 0)
        return 0.0f;

    if (norm[0] == 'M' || norm[0] == 'm') {
        if (uplo[0] == 'U' || uplo[0] == 'u') {
            for (j = 0; j < *n; j++) {
                for (i = 0; i <= (j < *m ? j : *m - 1); i++) {
                    value = fabsf(a[i + j * *lda]);
                    if (value > result)
                        result = value;
                }
            }
        } else {
            for (j = 0; j < *n; j++) {
                for (i = j; i < *m; i++) {
                    value = fabsf(a[i + j * *lda]);
                    if (value > result)
                        result = value;
                }
            }
        }
        if (diag_is_unit && result < 1.0f)
            result = 1.0f;
    } else if (norm[0] == 'I' || norm[0] == 'i') {
        if (uplo[0] == 'U' || uplo[0] == 'u') {
            for (i = 0; i < *m; i++) {
                sum = diag_is_unit ? 1.0f : (i < *n ? fabsf(a[i + i * *lda]) : 0.0f);
                for (j = i + 1; j < *n; j++)
                    sum += fabsf(a[i + j * *lda]);
                if (sum > result)
                    result = sum;
            }
        } else {
            for (i = 0; i < *m; i++) {
                sum = 0.0f;
                for (j = 0; j < i && j < *n; j++)
                    sum += fabsf(a[i + j * *lda]);
                if (i < *n)
                    sum += diag_is_unit ? 1.0f : fabsf(a[i + i * *lda]);
                if (sum > result)
                    result = sum;
            }
        }
    } else if (norm[0] == '1') {
        if (uplo[0] == 'U' || uplo[0] == 'u') {
            for (j = 0; j < *n; j++) {
                sum = diag_is_unit && j < *m ? 1.0f : 0.0f;
                int istart = diag_is_unit ? 0 : 0;
                int ilim = (j < *m ? j : *m - 1);
                for (i = istart; i <= ilim; i++) {
                    if (diag_is_unit && i == j)
                        continue;
                    sum += fabsf(a[i + j * *lda]);
                }
                if (diag_is_unit && j < *m) { /* already added 1.0f */
                } else
                    sum = 0.0f;
                /* simpler: standard 1-norm column sum */
                sum = diag_is_unit && j < *m ? 1.0f : 0.0f;
                for (i = 0; i <= ilim; i++) {
                    if (!(diag_is_unit && i == j))
                        sum += fabsf(a[i + j * *lda]);
                }
                if (sum > result)
                    result = sum;
            }
        } else {
            for (j = 0; j < *n; j++) {
                sum = diag_is_unit && j < *m ? 1.0f : 0.0f;
                for (i = j; i < *m; i++) {
                    if (!(diag_is_unit && i == j))
                        sum += fabsf(a[i + j * *lda]);
                }
                if (sum > result)
                    result = sum;
            }
        }
    } else { /* Frobenius */
        sum = diag_is_unit ? (float)(*m < *n ? *m : *n) : 0.0f;
        if (uplo[0] == 'U' || uplo[0] == 'u') {
            for (j = 0; j < *n; j++) {
                for (i = 0; i <= (j < *m ? j : *m - 1); i++) {
                    if (diag_is_unit && i == j)
                        continue;
                    value = fabsf(a[i + j * *lda]);
                    sum += value * value;
                }
            }
        } else {
            for (j = 0; j < *n; j++) {
                for (i = j; i < *m; i++) {
                    if (diag_is_unit && i == j)
                        continue;
                    value = fabsf(a[i + j * *lda]);
                    sum += value * value;
                }
            }
        }
        result = sqrtf(sum);
    }
    return result;
}
