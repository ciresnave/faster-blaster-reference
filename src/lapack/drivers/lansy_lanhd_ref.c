#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>


/* SLANSY - Single-precision symmetric matrix norm */
FBR_EXPORT float slansy_ref(char norm, char uplo, int n, const float *a, int lda, float *work)
{
    if (n <= 0)
        return 0.0f;

    switch (norm) {
    case 'M': { /* Max norm */
        float maxval = 0.0f;
        if (uplo == 'U') {
            for (int j = 0; j < n; j++) {
                for (int i = 0; i <= j; i++) {
                    float val = fabsf(a[i + j * lda]);
                    if (val > maxval)
                        maxval = val;
                }
            }
        } else {
            for (int j = 0; j < n; j++) {
                for (int i = j; i < n; i++) {
                    float val = fabsf(a[i + j * lda]);
                    if (val > maxval)
                        maxval = val;
                }
            }
        }
        return maxval;
    }
    case 'F': { /* Frobenius norm */
        float scale = 0.0f, sum = 1.0f;
        if (uplo == 'U') {
            for (int j = 0; j < n; j++) {
                for (int i = 0; i < j; i++) {
                    float val = fabsf(a[i + j * lda]);
                    if (scale < val) {
                        sum = 1.0f + sum * (scale / val) * (scale / val);
                        scale = val;
                    } else if (scale > 0.0f) {
                        sum += (val / scale) * (val / scale);
                    }
                }
                float diag = fabsf(a[j + j * lda]);
                if (scale < diag) {
                    sum = 1.0f + sum * (scale / diag) * (scale / diag);
                    scale = diag;
                } else if (scale > 0.0f) {
                    sum += (diag / scale) * (diag / scale);
                }
            }
        } else {
            for (int j = 0; j < n; j++) {
                float diag = fabsf(a[j + j * lda]);
                if (scale < diag) {
                    sum = 1.0f + sum * (scale / diag) * (scale / diag);
                    scale = diag;
                } else if (scale > 0.0f) {
                    sum += (diag / scale) * (diag / scale);
                }
                for (int i = j + 1; i < n; i++) {
                    float val = fabsf(a[i + j * lda]);
                    if (scale < val) {
                        sum = 1.0f + sum * (scale / val) * (scale / val);
                        scale = val;
                    } else if (scale > 0.0f) {
                        sum += (val / scale) * (val / scale);
                    }
                }
            }
        }
        return scale * sqrtf(sum);
    }
    case 'I':
    case 'O': { /* Infinity/One norm (same for symmetric) */
        if (work == NULL)
            return 0.0f;
        for (int i = 0; i < n; i++)
            work[i] = 0.0f;

        if (uplo == 'U') {
            for (int j = 0; j < n; j++) {
                float sum = fabsf(a[j + j * lda]);
                for (int i = 0; i < j; i++) {
                    float aij = fabsf(a[i + j * lda]);
                    work[i] += aij;
                    sum += aij;
                }
                work[j] = sum;
            }
        } else {
            for (int j = 0; j < n; j++) {
                work[j] = fabsf(a[j + j * lda]);
                for (int i = j + 1; i < n; i++) {
                    float aij = fabsf(a[i + j * lda]);
                    work[i] += aij;
                    work[j] += aij;
                }
            }
        }
        float maxval = 0.0f;
        for (int i = 0; i < n; i++) {
            if (work[i] > maxval)
                maxval = work[i];
        }
        return maxval;
    }
    default:
        return 0.0f;
    }
}

/* DLANSY - Double-precision symmetric matrix norm */
FBR_EXPORT double dlansy_ref(char norm, char uplo, int n, const double *a, int lda, double *work)
{
    if (n <= 0)
        return 0.0;

    switch (norm) {
    case 'M': { /* Max norm */
        double maxval = 0.0;
        if (uplo == 'U') {
            for (int j = 0; j < n; j++) {
                for (int i = 0; i <= j; i++) {
                    double val = fabs(a[i + j * lda]);
                    if (val > maxval)
                        maxval = val;
                }
            }
        } else {
            for (int j = 0; j < n; j++) {
                for (int i = j; i < n; i++) {
                    double val = fabs(a[i + j * lda]);
                    if (val > maxval)
                        maxval = val;
                }
            }
        }
        return maxval;
    }
    case 'F': { /* Frobenius norm */
        double scale = 0.0, sum = 1.0;
        if (uplo == 'U') {
            for (int j = 0; j < n; j++) {
                for (int i = 0; i < j; i++) {
                    double val = fabs(a[i + j * lda]);
                    if (scale < val) {
                        sum = 1.0 + sum * (scale / val) * (scale / val);
                        scale = val;
                    } else if (scale > 0.0) {
                        sum += (val / scale) * (val / scale);
                    }
                }
                double diag = fabs(a[j + j * lda]);
                if (scale < diag) {
                    sum = 1.0 + sum * (scale / diag) * (scale / diag);
                    scale = diag;
                } else if (scale > 0.0) {
                    sum += (diag / scale) * (diag / scale);
                }
            }
        } else {
            for (int j = 0; j < n; j++) {
                double diag = fabs(a[j + j * lda]);
                if (scale < diag) {
                    sum = 1.0 + sum * (scale / diag) * (scale / diag);
                    scale = diag;
                } else if (scale > 0.0) {
                    sum += (diag / scale) * (diag / scale);
                }
                for (int i = j + 1; i < n; i++) {
                    double val = fabs(a[i + j * lda]);
                    if (scale < val) {
                        sum = 1.0 + sum * (scale / val) * (scale / val);
                        scale = val;
                    } else if (scale > 0.0) {
                        sum += (val / scale) * (val / scale);
                    }
                }
            }
        }
        return scale * sqrt(sum);
    }
    case 'I':
    case 'O': { /* Infinity/One norm (same for symmetric) */
        if (work == NULL)
            return 0.0;
        for (int i = 0; i < n; i++)
            work[i] = 0.0;

        if (uplo == 'U') {
            for (int j = 0; j < n; j++) {
                double sum = fabs(a[j + j * lda]);
                for (int i = 0; i < j; i++) {
                    double aij = fabs(a[i + j * lda]);
                    work[i] += aij;
                    sum += aij;
                }
                work[j] = sum;
            }
        } else {
            for (int j = 0; j < n; j++) {
                work[j] = fabs(a[j + j * lda]);
                for (int i = j + 1; i < n; i++) {
                    double aij = fabs(a[i + j * lda]);
                    work[i] += aij;
                    work[j] += aij;
                }
            }
        }
        double maxval = 0.0;
        for (int i = 0; i < n; i++) {
            if (work[i] > maxval)
                maxval = work[i];
        }
        return maxval;
    }
    default:
        return 0.0;
    }
}

/* CLANHE - Complex single-precision Hermitian matrix norm */
FBR_EXPORT float clanhe_ref(char norm, char uplo, int n, const float _Complex *a, int lda, float *work)
{
    if (n <= 0)
        return 0.0f;

    switch (norm) {
    case 'M': { /* Max norm */
        float maxval = 0.0f;
        if (uplo == 'U') {
            for (int j = 0; j < n; j++) {
                for (int i = 0; i <= j; i++) {
                    float val = cabsf(a[i + j * lda]);
                    if (val > maxval)
                        maxval = val;
                }
            }
        } else {
            for (int j = 0; j < n; j++) {
                for (int i = j; i < n; i++) {
                    float val = cabsf(a[i + j * lda]);
                    if (val > maxval)
                        maxval = val;
                }
            }
        }
        return maxval;
    }
    case 'F': { /* Frobenius norm */
        float scale = 0.0f, sum = 1.0f;
        if (uplo == 'U') {
            for (int j = 0; j < n; j++) {
                for (int i = 0; i < j; i++) {
                    float val = cabsf(a[i + j * lda]);
                    if (scale < val) {
                        sum = 1.0f + sum * (scale / val) * (scale / val);
                        scale = val;
                    } else if (scale > 0.0f) {
                        sum += (val / scale) * (val / scale);
                    }
                }
                float diag = cabsf(a[j + j * lda]);
                if (scale < diag) {
                    sum = 1.0f + sum * (scale / diag) * (scale / diag);
                    scale = diag;
                } else if (scale > 0.0f) {
                    sum += (diag / scale) * (diag / scale);
                }
            }
        } else {
            for (int j = 0; j < n; j++) {
                float diag = cabsf(a[j + j * lda]);
                if (scale < diag) {
                    sum = 1.0f + sum * (scale / diag) * (scale / diag);
                    scale = diag;
                } else if (scale > 0.0f) {
                    sum += (diag / scale) * (diag / scale);
                }
                for (int i = j + 1; i < n; i++) {
                    float val = cabsf(a[i + j * lda]);
                    if (scale < val) {
                        sum = 1.0f + sum * (scale / val) * (scale / val);
                        scale = val;
                    } else if (scale > 0.0f) {
                        sum += (val / scale) * (val / scale);
                    }
                }
            }
        }
        return scale * sqrtf(sum);
    }
    case 'I':
    case 'O': { /* Infinity/One norm (same for Hermitian) */
        if (work == NULL)
            return 0.0f;
        for (int i = 0; i < n; i++)
            work[i] = 0.0f;

        if (uplo == 'U') {
            for (int j = 0; j < n; j++) {
                float sum = cabsf(a[j + j * lda]);
                for (int i = 0; i < j; i++) {
                    float aij = cabsf(a[i + j * lda]);
                    work[i] += aij;
                    sum += aij;
                }
                work[j] = sum;
            }
        } else {
            for (int j = 0; j < n; j++) {
                work[j] = cabsf(a[j + j * lda]);
                for (int i = j + 1; i < n; i++) {
                    float aij = cabsf(a[i + j * lda]);
                    work[i] += aij;
                    work[j] += aij;
                }
            }
        }
        float maxval = 0.0f;
        for (int i = 0; i < n; i++) {
            if (work[i] > maxval)
                maxval = work[i];
        }
        return maxval;
    }
    default:
        return 0.0f;
    }
}

/* ZLANHE - Complex double-precision Hermitian matrix norm */
FBR_EXPORT double zlanhe_ref(char norm, char uplo, int n, const double _Complex *a, int lda, double *work)
{
    if (n <= 0)
        return 0.0;

    switch (norm) {
    case 'M': { /* Max norm */
        double maxval = 0.0;
        if (uplo == 'U') {
            for (int j = 0; j < n; j++) {
                for (int i = 0; i <= j; i++) {
                    double val = cabs(a[i + j * lda]);
                    if (val > maxval)
                        maxval = val;
                }
            }
        } else {
            for (int j = 0; j < n; j++) {
                for (int i = j; i < n; i++) {
                    double val = cabs(a[i + j * lda]);
                    if (val > maxval)
                        maxval = val;
                }
            }
        }
        return maxval;
    }
    case 'F': { /* Frobenius norm */
        double scale = 0.0, sum = 1.0;
        if (uplo == 'U') {
            for (int j = 0; j < n; j++) {
                for (int i = 0; i < j; i++) {
                    double val = cabs(a[i + j * lda]);
                    if (scale < val) {
                        sum = 1.0 + sum * (scale / val) * (scale / val);
                        scale = val;
                    } else if (scale > 0.0) {
                        sum += (val / scale) * (val / scale);
                    }
                }
                double diag = cabs(a[j + j * lda]);
                if (scale < diag) {
                    sum = 1.0 + sum * (scale / diag) * (scale / diag);
                    scale = diag;
                } else if (scale > 0.0) {
                    sum += (diag / scale) * (diag / scale);
                }
            }
        } else {
            for (int j = 0; j < n; j++) {
                double diag = cabs(a[j + j * lda]);
                if (scale < diag) {
                    sum = 1.0 + sum * (scale / diag) * (scale / diag);
                    scale = diag;
                } else if (scale > 0.0) {
                    sum += (diag / scale) * (diag / scale);
                }
                for (int i = j + 1; i < n; i++) {
                    double val = cabs(a[i + j * lda]);
                    if (scale < val) {
                        sum = 1.0 + sum * (scale / val) * (scale / val);
                        scale = val;
                    } else if (scale > 0.0) {
                        sum += (val / scale) * (val / scale);
                    }
                }
            }
        }
        return scale * sqrt(sum);
    }
    case 'I':
    case 'O': { /* Infinity/One norm (same for Hermitian) */
        if (work == NULL)
            return 0.0;
        for (int i = 0; i < n; i++)
            work[i] = 0.0;

        if (uplo == 'U') {
            for (int j = 0; j < n; j++) {
                double sum = cabs(a[j + j * lda]);
                for (int i = 0; i < j; i++) {
                    double aij = cabs(a[i + j * lda]);
                    work[i] += aij;
                    sum += aij;
                }
                work[j] = sum;
            }
        } else {
            for (int j = 0; j < n; j++) {
                work[j] = cabs(a[j + j * lda]);
                for (int i = j + 1; i < n; i++) {
                    double aij = cabs(a[i + j * lda]);
                    work[i] += aij;
                    work[j] += aij;
                }
            }
        }
        double maxval = 0.0;
        for (int i = 0; i < n; i++) {
            if (work[i] > maxval)
                maxval = work[i];
        }
        return maxval;
    }
    default:
        return 0.0;
    }
}

