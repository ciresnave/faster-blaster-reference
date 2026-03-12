#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
#include <string.h>

/* SGEBRD: Reduce general matrix to bidiagonal form (single precision) */
FBR_EXPORT void sgebrd_(int *m, int *n, float *a, int *lda, float *d, float *e,
             float *tauq, float *taup, float *work, int *lwork, int *info)
{
    *info = 0;
    if (*m < 0) *info = -1;
    if (*n < 0) *info = -2;
    if (*lda < (*m > 1 ? *m : 1)) *info = -4;
    if (*lwork < (*m + *n) && *lwork != -1) *info = -9;
    if (*info != 0) return;
    
    int minmn = (*m < *n) ? *m : *n;
    
    /* Query mode */
    if (*lwork == -1) {
        work[0] = (float)(*m + *n);
        return;
    }
    
    if (*m >= *n) {
        /* M >= N: reduce columns first */
        for (int i = 0; i < minmn; i++) {
            /* Apply Householder from left to reduce column i */
            float *a_col = a + i * (*lda);
            float sigma = 0.0f;
            float alpha = a_col[i];
            
            for (int j = i; j < *m; j++) {
                sigma += a_col[j] * a_col[j];
            }
            sigma = sqrtf(sigma);
            if (sigma > 0.0f) sigma = (alpha >= 0.0f) ? sigma : -sigma;
            
            float tau = 0.0f;
            if (sigma != 0.0f && sigma != alpha) {
                tau = (sigma - alpha) / sigma;
                float scale = 1.0f / (alpha - sigma);
                for (int j = i + 1; j < *m; j++) {
                    a_col[j] *= scale;
                }
            }
            tauq[i] = tau;
            d[i] = sigma;
            
            /* Apply Householder to rows i:m, columns i+1:n */
            if (i < *n - 1 && tau != 0.0f) {
                /* Compute v^T * A(i:m, i+1:n) */
                for (int j = i + 1; j < *n; j++) {
                    float *a_j = a + j * (*lda);
                    float sum = a_j[i];
                    for (int l = i + 1; l < *m; l++) {
                        sum += a_col[l] * a_j[l];
                    }
                    work[j - i - 1] = sum;
                }
                
                /* Update A -= tau * v * work^T */
                for (int j = i + 1; j < *n; j++) {
                    float *a_j = a + j * (*lda);
                    float w = work[j - i - 1];
                    a_j[i] -= tau * w;
                    for (int l = i + 1; l < *m; l++) {
                        a_j[l] -= tau * a_col[l] * w;
                    }
                }
            }
            
            if (i < minmn - 1) {
                /* Apply Householder from right to reduce row i */
                float *row_i = a + i;
                sigma = 0.0f;
                alpha = row_i[i * (*lda) + *lda];
                
                for (int j = i + 1; j < *n; j++) {
                    sigma += row_i[j * (*lda)] * row_i[j * (*lda)];
                }
                sigma = sqrtf(sigma);
                if (sigma > 0.0f) sigma = (alpha >= 0.0f) ? sigma : -sigma;
                
                float tau = 0.0f;
                if (sigma != 0.0f && sigma != alpha) {
                    tau = (sigma - alpha) / sigma;
                    float scale = 1.0f / (alpha - sigma);
                    for (int j = i + 1; j < *n; j++) {
                        row_i[j * (*lda)] *= scale;
                    }
                }
                taup[i] = tau;
                e[i] = sigma;
                
                /* Apply Householder to rows i+1:m, columns i:n */
                if (i + 1 < *m && tau != 0.0f) {
                    /* Compute A(i+1:m, i:n) * v */
                    for (int k = i + 1; k < *m; k++) {
                        float *a_k = a + k;
                        float sum = a_k[i * (*lda)];
                        for (int j = i + 1; j < *n; j++) {
                            sum += a_k[j * (*lda)] * row_i[j * (*lda)];
                        }
                        work[k - i - 1] = sum;
                    }
                    
                    /* Update A -= work * v^T */
                    for (int k = i + 1; k < *m; k++) {
                        float *a_k = a + k;
                        float w = work[k - i - 1];
                        a_k[i * (*lda)] -= tau * w;
                        for (int j = i + 1; j < *n; j++) {
                            a_k[j * (*lda)] -= tau * w * row_i[j * (*lda)];
                        }
                    }
                }
            }
        }
    } else {
        /* M < N: reduce rows first */
        for (int i = 0; i < minmn; i++) {
            /* Apply Householder from right to reduce row i */
            float *row_i = a + i;
            float sigma = 0.0f;
            float alpha = row_i[i * (*lda)];
            
            for (int j = i; j < *n; j++) {
                sigma += row_i[j * (*lda)] * row_i[j * (*lda)];
            }
            sigma = sqrtf(sigma);
            if (sigma > 0.0f) sigma = (alpha >= 0.0f) ? sigma : -sigma;
            
            float tau = 0.0f;
            if (sigma != 0.0f && sigma != alpha) {
                tau = (sigma - alpha) / sigma;
                float scale = 1.0f / (alpha - sigma);
                for (int j = i + 1; j < *n; j++) {
                    row_i[j * (*lda)] *= scale;
                }
            }
            taup[i] = tau;
            d[i] = sigma;
            
            /* Apply Householder to rows i+1:m, columns i:n */
            if (i < *m - 1 && tau != 0.0f) {
                /* Compute A(i+1:m, i:n) * v */
                for (int k = i + 1; k < *m; k++) {
                    float *a_k = a + k;
                    float sum = a_k[i * (*lda)];
                    for (int j = i + 1; j < *n; j++) {
                        sum += a_k[j * (*lda)] * row_i[j * (*lda)];
                    }
                    work[k - i - 1] = sum;
                }
                
                /* Update A -= work * v^T */
                for (int k = i + 1; k < *m; k++) {
                    float *a_k = a + k;
                    float w = work[k - i - 1];
                    a_k[i * (*lda)] -= tau * w;
                    for (int j = i + 1; j < *n; j++) {
                        a_k[j * (*lda)] -= tau * w * row_i[j * (*lda)];
                    }
                }
            }
            
            if (i < minmn - 1) {
                /* Apply Householder from left to reduce column i+1 */
                float *a_col = a + (i + 1) * (*lda);
                sigma = 0.0f;
                alpha = a_col[i + 1];
                
                for (int j = i + 1; j < *m; j++) {
                    sigma += a_col[j] * a_col[j];
                }
                sigma = sqrtf(sigma);
                if (sigma > 0.0f) sigma = (alpha >= 0.0f) ? sigma : -sigma;
                
                float tau = 0.0f;
                if (sigma != 0.0f && sigma != alpha) {
                    tau = (sigma - alpha) / sigma;
                    float scale = 1.0f / (alpha - sigma);
                    for (int j = i + 2; j < *m; j++) {
                        a_col[j] *= scale;
                    }
                }
                tauq[i] = tau;
                e[i] = sigma;
                
                /* Apply Householder to rows i+1:m, columns i+1:n */
                if (i + 1 < *n && tau != 0.0f) {
                    /* Compute v^T * A(i+1:m, i+1:n) */
                    for (int j = i + 1; j < *n; j++) {
                        float *a_j = a + j * (*lda);
                        float sum = a_j[i + 1];
                        for (int l = i + 2; l < *m; l++) {
                            sum += a_col[l] * a_j[l];
                        }
                        work[j - i - 1] = sum;
                    }
                    
                    /* Update A -= tau * v * work^T */
                    for (int j = i + 1; j < *n; j++) {
                        float *a_j = a + j * (*lda);
                        float w = work[j - i - 1];
                        a_j[i + 1] -= tau * w;
                        for (int l = i + 2; l < *m; l++) {
                            a_j[l] -= tau * a_col[l] * w;
                        }
                    }
                }
            }
        }
    }
}

/* DGEBRD: Reduce general matrix to bidiagonal form (double precision) */
FBR_EXPORT void dgebrd_(int *m, int *n, double *a, int *lda, double *d, double *e,
             double *tauq, double *taup, double *work, int *lwork, int *info)
{
    *info = 0;
    if (*m < 0) *info = -1;
    if (*n < 0) *info = -2;
    if (*lda < (*m > 1 ? *m : 1)) *info = -4;
    if (*lwork < (*m + *n) && *lwork != -1) *info = -9;
    if (*info != 0) return;
    
    int minmn = (*m < *n) ? *m : *n;
    
    /* Query mode */
    if (*lwork == -1) {
        work[0] = (double)(*m + *n);
        return;
    }
    
    if (*m >= *n) {
        /* M >= N: reduce columns first */
        for (int i = 0; i < minmn; i++) {
            /* Apply Householder from left to reduce column i */
            double *a_col = a + i * (*lda);
            double sigma = 0.0;
            double alpha = a_col[i];
            
            for (int j = i; j < *m; j++) {
                sigma += a_col[j] * a_col[j];
            }
            sigma = sqrt(sigma);
            if (sigma > 0.0) sigma = (alpha >= 0.0) ? sigma : -sigma;
            
            double tau = 0.0;
            if (sigma != 0.0 && sigma != alpha) {
                tau = (sigma - alpha) / sigma;
                double scale = 1.0 / (alpha - sigma);
                for (int j = i + 1; j < *m; j++) {
                    a_col[j] *= scale;
                }
            }
            tauq[i] = tau;
            d[i] = sigma;
            
            /* Apply Householder to rows i:m, columns i+1:n */
            if (i < *n - 1 && tau != 0.0) {
                /* Compute v^T * A(i:m, i+1:n) */
                for (int j = i + 1; j < *n; j++) {
                    double *a_j = a + j * (*lda);
                    double sum = a_j[i];
                    for (int l = i + 1; l < *m; l++) {
                        sum += a_col[l] * a_j[l];
                    }
                    work[j - i - 1] = sum;
                }
                
                /* Update A -= tau * v * work^T */
                for (int j = i + 1; j < *n; j++) {
                    double *a_j = a + j * (*lda);
                    double w = work[j - i - 1];
                    a_j[i] -= tau * w;
                    for (int l = i + 1; l < *m; l++) {
                        a_j[l] -= tau * a_col[l] * w;
                    }
                }
            }
            
            if (i < minmn - 1) {
                /* Apply Householder from right to reduce row i */
                double *row_i = a + i;
                sigma = 0.0;
                alpha = row_i[i * (*lda) + *lda];
                
                for (int j = i + 1; j < *n; j++) {
                    sigma += row_i[j * (*lda)] * row_i[j * (*lda)];
                }
                sigma = sqrt(sigma);
                if (sigma > 0.0) sigma = (alpha >= 0.0) ? sigma : -sigma;
                
                double tau = 0.0;
                if (sigma != 0.0 && sigma != alpha) {
                    tau = (sigma - alpha) / sigma;
                    double scale = 1.0 / (alpha - sigma);
                    for (int j = i + 1; j < *n; j++) {
                        row_i[j * (*lda)] *= scale;
                    }
                }
                taup[i] = tau;
                e[i] = sigma;
                
                /* Apply Householder to rows i+1:m, columns i:n */
                if (i + 1 < *m && tau != 0.0) {
                    /* Compute A(i+1:m, i:n) * v */
                    for (int k = i + 1; k < *m; k++) {
                        double *a_k = a + k;
                        double sum = a_k[i * (*lda)];
                        for (int j = i + 1; j < *n; j++) {
                            sum += a_k[j * (*lda)] * row_i[j * (*lda)];
                        }
                        work[k - i - 1] = sum;
                    }
                    
                    /* Update A -= work * v^T */
                    for (int k = i + 1; k < *m; k++) {
                        double *a_k = a + k;
                        double w = work[k - i - 1];
                        a_k[i * (*lda)] -= tau * w;
                        for (int j = i + 1; j < *n; j++) {
                            a_k[j * (*lda)] -= tau * w * row_i[j * (*lda)];
                        }
                    }
                }
            }
        }
    } else {
        /* M < N: reduce rows first */
        for (int i = 0; i < minmn; i++) {
            /* Apply Householder from right to reduce row i */
            double *row_i = a + i;
            double sigma = 0.0;
            double alpha = row_i[i * (*lda)];
            
            for (int j = i; j < *n; j++) {
                sigma += row_i[j * (*lda)] * row_i[j * (*lda)];
            }
            sigma = sqrt(sigma);
            if (sigma > 0.0) sigma = (alpha >= 0.0) ? sigma : -sigma;
            
            double tau = 0.0;
            if (sigma != 0.0 && sigma != alpha) {
                tau = (sigma - alpha) / sigma;
                double scale = 1.0 / (alpha - sigma);
                for (int j = i + 1; j < *n; j++) {
                    row_i[j * (*lda)] *= scale;
                }
            }
            taup[i] = tau;
            d[i] = sigma;
            
            /* Apply Householder to rows i+1:m, columns i:n */
            if (i < *m - 1 && tau != 0.0) {
                /* Compute A(i+1:m, i:n) * v */
                for (int k = i + 1; k < *m; k++) {
                    double *a_k = a + k;
                    double sum = a_k[i * (*lda)];
                    for (int j = i + 1; j < *n; j++) {
                        sum += a_k[j * (*lda)] * row_i[j * (*lda)];
                    }
                    work[k - i - 1] = sum;
                }
                
                /* Update A -= work * v^T */
                for (int k = i + 1; k < *m; k++) {
                    double *a_k = a + k;
                    double w = work[k - i - 1];
                    a_k[i * (*lda)] -= tau * w;
                    for (int j = i + 1; j < *n; j++) {
                        a_k[j * (*lda)] -= tau * w * row_i[j * (*lda)];
                    }
                }
            }
            
            if (i < minmn - 1) {
                /* Apply Householder from left to reduce column i+1 */
                double *a_col = a + (i + 1) * (*lda);
                sigma = 0.0;
                alpha = a_col[i + 1];
                
                for (int j = i + 1; j < *m; j++) {
                    sigma += a_col[j] * a_col[j];
                }
                sigma = sqrt(sigma);
                if (sigma > 0.0) sigma = (alpha >= 0.0) ? sigma : -sigma;
                
                double tau = 0.0;
                if (sigma != 0.0 && sigma != alpha) {
                    tau = (sigma - alpha) / sigma;
                    double scale = 1.0 / (alpha - sigma);
                    for (int j = i + 2; j < *m; j++) {
                        a_col[j] *= scale;
                    }
                }
                tauq[i] = tau;
                e[i] = sigma;
                
                /* Apply Householder to rows i+1:m, columns i+1:n */
                if (i + 1 < *n && tau != 0.0) {
                    /* Compute v^T * A(i+1:m, i+1:n) */
                    for (int j = i + 1; j < *n; j++) {
                        double *a_j = a + j * (*lda);
                        double sum = a_j[i + 1];
                        for (int l = i + 2; l < *m; l++) {
                            sum += a_col[l] * a_j[l];
                        }
                        work[j - i - 1] = sum;
                    }
                    
                    /* Update A -= tau * v * work^T */
                    for (int j = i + 1; j < *n; j++) {
                        double *a_j = a + j * (*lda);
                        double w = work[j - i - 1];
                        a_j[i + 1] -= tau * w;
                        for (int l = i + 2; l < *m; l++) {
                            a_j[l] -= tau * a_col[l] * w;
                        }
                    }
                }
            }
        }
    }
}

/* Phase 5b: Complex variants deferred */
FBR_EXPORT void cgebrd_(int *m, int *n, float *a, int *lda, float *d, float *e,
             float *tauq, float *taup, float *work, int *lwork, int *info)
{
    /* Phase 5b: Deferred - requires complex Householder infrastructure */
    *info = -1;
}

FBR_EXPORT void zgebrd_(int *m, int *n, double *a, int *lda, double *d, double *e,
             double *tauq, double *taup, double *work, int *lwork, int *info)
{
    /* Phase 5b: Deferred - requires complex Householder infrastructure */
    *info = -1;
}

/* dgebrd: no-underscore C alias for Fortran-convention dgebrd_ */
FBR_EXPORT void dgebrd(int *m, int *n, double *a, int *lda, double *d, double *e,
             double *tauq, double *taup, double *work, int *lwork, int *info) {
    dgebrd_(m, n, a, lda, d, e, tauq, taup, work, lwork, info);
}

/* sgebrd: no-underscore C alias for Fortran-convention sgebrd_ */
FBR_EXPORT void sgebrd(int *m, int *n, float *a, int *lda, float *d, float *e,
             float *tauq, float *taup, float *work, int *lwork, int *info) {
    sgebrd_(m, n, a, lda, d, e, tauq, taup, work, lwork, info);
}
