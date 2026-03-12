#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>


/* SLANTR - Single-precision triangular matrix norm */
FBR_EXPORT float slantr_ref(char norm, char uplo, char diag, int m, int n, const float *a, int lda, float *work)
{
    if (m <= 0 || n <= 0) return 0.0F;
    
    switch (norm) {
        case 'M': {
            float maxval = 0.0F;
            if (uplo == 'U') {
                for (int j = 0; j < n; j++) {
                    for (int i = 0; i < m && i <= j; i++) {
                        float val = (i == j && diag == 'U') ? 1.0F : fabsf(a[i + j*lda]);
                        if (val > maxval) maxval = val;
                    }
                }
            } else {
                for (int j = 0; j < n; j++) {
                    for (int i = j; i < m; i++) {
                        float val = (i == j && diag == 'U') ? 1.0F : fabsf(a[i + j*lda]);
                        if (val > maxval) maxval = val;
                    }
                }
            }
            return maxval;
        }
        default:
            return 0.0F;
    }
}

/* DLANTR - Double-precision triangular matrix norm */
FBR_EXPORT double dlantr_ref(char norm, char uplo, char diag, int m, int n, const double *a, int lda, double *work)
{
    if (m <= 0 || n <= 0) return 0.0;
    
    switch (norm) {
        case 'M': {
            double maxval = 0.0;
            if (uplo == 'U') {
                for (int j = 0; j < n; j++) {
                    for (int i = 0; i < m && i <= j; i++) {
                        double val = (i == j && diag == 'U') ? 1.0 : fabs(a[i + j*lda]);
                        if (val > maxval) maxval = val;
                    }
                }
            } else {
                for (int j = 0; j < n; j++) {
                    for (int i = j; i < m; i++) {
                        double val = (i == j && diag == 'U') ? 1.0 : fabs(a[i + j*lda]);
                        if (val > maxval) maxval = val;
                    }
                }
            }
            return maxval;
        }
        default:
            return 0.0;
    }
}

/* CLANTR - Complex single-precision triangular matrix norm */
FBR_EXPORT float clantr_ref(char norm, char uplo, char diag, int m, int n, const float _Complex *a, int lda, float *work)
{
    if (m <= 0 || n <= 0) return 0.0F;
    
    switch (norm) {
        case 'M': {
            float maxval = 0.0F;
            if (uplo == 'U') {
                for (int j = 0; j < n; j++) {
                    for (int i = 0; i < m && i <= j; i++) {
                        float val = (i == j && diag == 'U') ? 1.0F : cabsf(a[i + j*lda]);
                        if (val > maxval) maxval = val;
                    }
                }
            } else {
                for (int j = 0; j < n; j++) {
                    for (int i = j; i < m; i++) {
                        float val = (i == j && diag == 'U') ? 1.0F : cabsf(a[i + j*lda]);
                        if (val > maxval) maxval = val;
                    }
                }
            }
            return maxval;
        }
        default:
            return 0.0F;
    }
}

/* ZLANTR - Complex double-precision triangular matrix norm */
FBR_EXPORT double zlantr_ref(char norm, char uplo, char diag, int m, int n, const double _Complex *a, int lda, double *work)
{
    if (m <= 0 || n <= 0) return 0.0;
    
    switch (norm) {
        case 'M': {
            double maxval = 0.0;
            if (uplo == 'U') {
                for (int j = 0; j < n; j++) {
                    for (int i = 0; i < m && i <= j; i++) {
                        double val = (i == j && diag == 'U') ? 1.0 : cabs(a[i + j*lda]);
                        if (val > maxval) maxval = val;
                    }
                }
            } else {
                for (int j = 0; j < n; j++) {
                    for (int i = j; i < m; i++) {
                        double val = (i == j && diag == 'U') ? 1.0 : cabs(a[i + j*lda]);
                        if (val > maxval) maxval = val;
                    }
                }
            }
            return maxval;
        }
        default:
            return 0.0;
    }
}

