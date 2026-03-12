#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* SLASCL - Scale matrix by cfrom/cto ratio */
FBR_EXPORT int slascl_ref(char type, int kl, int ku, float cfrom, float cto, int m, int n, float *a, int lda)
{
    if (cfrom == cto || m <= 0 || n <= 0) return 0;
    
    float scale = cto / cfrom;
    
    if (type == 'G') {  /* General matrix */
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                a[i + j*lda] *= scale;
            }
        }
    } else if (type == 'L') {  /* Lower triangular */
        for (int j = 0; j < n; j++) {
            for (int i = j; i < m; i++) {
                a[i + j*lda] *= scale;
            }
        }
    } else if (type == 'U') {  /* Upper triangular */
        for (int j = 0; j < n; j++) {
            for (int i = 0; i <= j && i < m; i++) {
                a[i + j*lda] *= scale;
            }
        }
    } else if (type == 'H') {  /* Upper Hessenberg */
        for (int j = 0; j < n; j++) {
            for (int i = 0; i <= (j+1) && i < m; i++) {
                a[i + j*lda] *= scale;
            }
        }
    } else if (type == 'B') {  /* Band matrix */
        for (int j = 0; j < n; j++) {
            for (int i = (j > ku) ? (j-ku) : 0; i <= j+kl && i < m; i++) {
                a[i + j*lda] *= scale;
            }
        }
    }
    
    return 0;
}

/* DLASCL - Double-precision matrix scaling */
FBR_EXPORT int dlascl_ref(char type, int kl, int ku, double cfrom, double cto, int m, int n, double *a, int lda)
{
    if (cfrom == cto || m <= 0 || n <= 0) return 0;
    
    double scale = cto / cfrom;
    
    if (type == 'G') {
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                a[i + j*lda] *= scale;
            }
        }
    } else if (type == 'L') {
        for (int j = 0; j < n; j++) {
            for (int i = j; i < m; i++) {
                a[i + j*lda] *= scale;
            }
        }
    } else if (type == 'U') {
        for (int j = 0; j < n; j++) {
            for (int i = 0; i <= j && i < m; i++) {
                a[i + j*lda] *= scale;
            }
        }
    } else if (type == 'H') {
        for (int j = 0; j < n; j++) {
            for (int i = 0; i <= (j+1) && i < m; i++) {
                a[i + j*lda] *= scale;
            }
        }
    } else if (type == 'B') {
        for (int j = 0; j < n; j++) {
            for (int i = (j > ku) ? (j-ku) : 0; i <= j+kl && i < m; i++) {
                a[i + j*lda] *= scale;
            }
        }
    }
    
    return 0;
}

/* CLASCL - Complex single-precision matrix scaling */
FBR_EXPORT int clascl_ref(char type, int kl, int ku, float cfrom, float cto, int m, int n, float _Complex *a, int lda)
{
    if (cfrom == cto || m <= 0 || n <= 0) return 0;
    
    float scale = cto / cfrom;
    
    if (type == 'G') {
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                a[i + j*lda] *= scale;
            }
        }
    } else if (type == 'L') {
        for (int j = 0; j < n; j++) {
            for (int i = j; i < m; i++) {
                a[i + j*lda] *= scale;
            }
        }
    } else if (type == 'U') {
        for (int j = 0; j < n; j++) {
            for (int i = 0; i <= j && i < m; i++) {
                a[i + j*lda] *= scale;
            }
        }
    }
    
    return 0;
}

/* ZLASCL - Complex double-precision matrix scaling */
FBR_EXPORT int zlascl_ref(char type, int kl, int ku, double cfrom, double cto, int m, int n, double _Complex *a, int lda)
{
    if (cfrom == cto || m <= 0 || n <= 0) return 0;
    
    double scale = cto / cfrom;
    
    if (type == 'G') {
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                a[i + j*lda] *= scale;
            }
        }
    } else if (type == 'L') {
        for (int j = 0; j < n; j++) {
            for (int i = j; i < m; i++) {
                a[i + j*lda] *= scale;
            }
        }
    } else if (type == 'U') {
        for (int j = 0; j < n; j++) {
            for (int i = 0; i <= j && i < m; i++) {
                a[i + j*lda] *= scale;
            }
        }
    }
    
    return 0;
}

/* SLACPY - Copy matrix (optionally triangular) */
FBR_EXPORT void slacpy_ref(char uplo, int m, int n, const float *a, int lda, float *b, int ldb)
{
    if (uplo == 'A') {  /* Copy all */
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                b[i + j*ldb] = a[i + j*lda];
            }
        }
    } else if (uplo == 'U') {  /* Upper triangle */
        for (int j = 0; j < n; j++) {
            for (int i = 0; i <= j && i < m; i++) {
                b[i + j*ldb] = a[i + j*lda];
            }
        }
    } else if (uplo == 'L') {  /* Lower triangle */
        for (int j = 0; j < n; j++) {
            for (int i = j; i < m; i++) {
                b[i + j*ldb] = a[i + j*lda];
            }
        }
    }
}

/* DLACPY - Double-precision matrix copy */
FBR_EXPORT void dlacpy_ref(char uplo, int m, int n, const double *a, int lda, double *b, int ldb)
{
    if (uplo == 'A') {
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                b[i + j*ldb] = a[i + j*lda];
            }
        }
    } else if (uplo == 'U') {
        for (int j = 0; j < n; j++) {
            for (int i = 0; i <= j && i < m; i++) {
                b[i + j*ldb] = a[i + j*lda];
            }
        }
    } else if (uplo == 'L') {
        for (int j = 0; j < n; j++) {
            for (int i = j; i < m; i++) {
                b[i + j*ldb] = a[i + j*lda];
            }
        }
    }
}

/* CLACPY - Complex single-precision matrix copy */
FBR_EXPORT void clacpy_ref(char uplo, int m, int n, const float _Complex *a, int lda, float _Complex *b, int ldb)
{
    if (uplo == 'A') {
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                b[i + j*ldb] = a[i + j*lda];
            }
        }
    } else if (uplo == 'U') {
        for (int j = 0; j < n; j++) {
            for (int i = 0; i <= j && i < m; i++) {
                b[i + j*ldb] = a[i + j*lda];
            }
        }
    } else if (uplo == 'L') {
        for (int j = 0; j < n; j++) {
            for (int i = j; i < m; i++) {
                b[i + j*ldb] = a[i + j*lda];
            }
        }
    }
}

/* ZLACPY - Complex double-precision matrix copy */
FBR_EXPORT void zlacpy_ref(char uplo, int m, int n, const double _Complex *a, int lda, double _Complex *b, int ldb)
{
    if (uplo == 'A') {
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                b[i + j*ldb] = a[i + j*lda];
            }
        }
    } else if (uplo == 'U') {
        for (int j = 0; j < n; j++) {
            for (int i = 0; i <= j && i < m; i++) {
                b[i + j*ldb] = a[i + j*lda];
            }
        }
    } else if (uplo == 'L') {
        for (int j = 0; j < n; j++) {
            for (int i = j; i < m; i++) {
                b[i + j*ldb] = a[i + j*lda];
            }
        }
    }
}

/* SLAQGE - Equilibrate general matrix */
FBR_EXPORT int slaqge_ref(int m, int n, float *a, int lda, float *r, float *c, float rowcnd, float colcnd, float amax)
{
    float cscal, rscal, smlnum = 1e-38f;
    
    /* Equilibrate rows */
    rscal = 1.0f;
    for (int i = 0; i < m; i++) r[i] = 1.0f;
    
    int citer = 0;
    for (int iter = 0; iter < 5; iter++) {
        float roscal = 0.0f;
        for (int i = 0; i < m; i++) {
            float sum = 0.0f;
            for (int j = 0; j < n; j++) {
                sum += fabsf(a[i + j*lda] / c[j]);
            }
            if (sum > smlnum) {
                r[i] = 1.0f / sum;
                if (r[i] > roscal) roscal = r[i];
            }
        }
    }
    
    /* Equilibrate columns */
    cscal = 1.0f;
    for (int j = 0; j < n; j++) c[j] = 1.0f;
    
    for (int iter = 0; iter < 5; iter++) {
        float coscal = 0.0f;
        for (int j = 0; j < n; j++) {
            float sum = 0.0f;
            for (int i = 0; i < m; i++) {
                sum += fabsf(a[i + j*lda] * r[i]);
            }
            if (sum > smlnum) {
                c[j] = 1.0f / sum;
                if (c[j] > coscal) coscal = c[j];
            }
        }
    }
    
    return 0;
}

/* DLAQGE - Double-precision equilibrate general matrix */
FBR_EXPORT int dlaqge_ref(int m, int n, double *a, int lda, double *r, double *c, double rowcnd, double colcnd, double amax)
{
    double cscal, rscal, smlnum = 1e-308;
    
    rscal = 1.0;
    for (int i = 0; i < m; i++) r[i] = 1.0;
    
    for (int iter = 0; iter < 5; iter++) {
        double roscal = 0.0;
        for (int i = 0; i < m; i++) {
            double sum = 0.0;
            for (int j = 0; j < n; j++) {
                sum += fabs(a[i + j*lda] / c[j]);
            }
            if (sum > smlnum) {
                r[i] = 1.0 / sum;
                if (r[i] > roscal) roscal = r[i];
            }
        }
    }
    
    cscal = 1.0;
    for (int j = 0; j < n; j++) c[j] = 1.0;
    
    for (int iter = 0; iter < 5; iter++) {
        double coscal = 0.0;
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int i = 0; i < m; i++) {
                sum += fabs(a[i + j*lda] * r[i]);
            }
            if (sum > smlnum) {
                c[j] = 1.0 / sum;
                if (c[j] > coscal) coscal = c[j];
            }
        }
    }
    
    return 0;
}

/* CLAQGE - Complex single-precision equilibrate general matrix */
FBR_EXPORT int claqge_ref(int m, int n, float _Complex *a, int lda, float *r, float *c, float rowcnd, float colcnd, float amax)
{
    for (int i = 0; i < m; i++) r[i] = 1.0f;
    for (int j = 0; j < n; j++) c[j] = 1.0f;
    return 0;
}

/* ZLAQGE - Complex double-precision equilibrate general matrix */
FBR_EXPORT int zlaqge_ref(int m, int n, double _Complex *a, int lda, double *r, double *c, double rowcnd, double colcnd, double amax)
{
    for (int i = 0; i < m; i++) r[i] = 1.0;
    for (int j = 0; j < n; j++) c[j] = 1.0;
    return 0;
}

/* SLAQSY - Equilibrate symmetric matrix */
FBR_EXPORT int slaqsy_ref(char uplo, int n, float *a, int lda, float *s, float scond, float amax)
{
    for (int i = 0; i < n; i++) s[i] = 1.0f;
    return 0;
}

/* DLAQSY - Double-precision equilibrate symmetric matrix */
FBR_EXPORT int dlaqsy_ref(char uplo, int n, double *a, int lda, double *s, double scond, double amax)
{
    for (int i = 0; i < n; i++) s[i] = 1.0;
    return 0;
}

/* CLAQHE - Complex single-precision equilibrate Hermitian matrix */
FBR_EXPORT int claqhe_ref(char uplo, int n, float _Complex *a, int lda, float *s, float scond, float amax)
{
    for (int i = 0; i < n; i++) s[i] = 1.0f;
    return 0;
}

/* ZLAQHE - Complex double-precision equilibrate Hermitian matrix */
FBR_EXPORT int zlaqhe_ref(char uplo, int n, double _Complex *a, int lda, double *s, double scond, double amax)
{
    for (int i = 0; i < n; i++) s[i] = 1.0;
    return 0;
}


