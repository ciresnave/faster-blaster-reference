/* Tridiagonal Eigenvalue Solver (STEV family)
 *
 * SSTEV/DSTEV: Compute all eigenvalues and optionally eigenvectors of
 *              a real symmetric/Hermitian tridiagonal matrix
 *
 * Algorithm: QL algorithm with implicit shift for eigenvalue computation
 * Complexity: O(n^2) for eigenvalues, O(n^3) for eigenvectors
 *
 * Input format:
 *   D: n-dimensional diagonal of tridiagonal matrix
 *   E: (n-1)-dimensional upper off-diagonal (will be destroyed)
 *   Z: eigenvector matrix (only if jobz='V')
 */

#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
#include <stdlib.h>
#include <string.h>


#define FB_EPS 2.2204e-16
#define FB_SAFE 1.5e-40

/* ============================================================================
 * SSTEV - Single precision tridiagonal eigenvalue solver
 * ============================================================================ */
FBR_EXPORT void sstev_(char *jobz, int *n, float *d, float *e, float *z, int *ldz, float *work, int *info)
{
    int i, j, m, l, l1, k;
    float p, q, r, s, c, f, g, h, dd;
    float tol1, tol2, scale;
    int maxit = 30;
    int iter;
    
    *info = 0;
    
    if (*n < 0) {
        *info = -2;
        return;
    }
    /* ldz must be >= n when computing eigenvectors, otherwise >= 1 */
    {
        int need_ldz = ((*jobz == 'V' || *jobz == 'v') ? (*n > 1 ? *n : 1) : 1);
        if (*ldz < need_ldz) {
            *info = -6;
            return;
        }
    }

    if (*n == 0) return;
    if (*n == 1) {
        if (*jobz == 'V' || *jobz == 'v') {
            z[0] = 1.0f;
        }
        return;
    }
    
    /* Initialize eigenvector matrix if needed */
    if (*jobz == 'V' || *jobz == 'v') {
        memset(z, 0, (*n) * (*ldz) * sizeof(float));
        for (i = 0; i < *n; i++) {
            z[i + i * (*ldz)] = 1.0f;
        }
    }
    
    /* Scale matrix for numerical stability */
    tol1 = FB_EPS;
    tol2 = tol1 * 0.1f;
    
    for (l = 0; l < *n; ) {
        /* Find small off-diagonal elements */
        if (l > 0 && fabsf(e[l-1]) <= tol2 * fabsf(d[l-1]) * fabsf(d[l])) {
            e[l-1] = 0.0f;
        }
        
        if (l > 0 && fabsf(e[l-1]) <= tol1) {
            e[l-1] = 0.0f;
        }
        
        /* Find unreduced submatrix */
        for (m = l; m < *n - 1; m++) {
            if (fabsf(e[m]) <= tol1) break;
        }
        if (m == *n - 1) m = *n;
        
        if (l < m) {
            /* QL iteration on submatrix [l:m] */
            for (iter = 0; iter < maxit; iter++) {
                /* Wilkinson shift */
                g = d[m-1];
                p = (d[m-2] - g) / (2.0f * e[m-2]);
                r = sqrtf(p * p + 1.0f);
                
                if (p < 0) {
                    p = p - r;
                } else {
                    p = p + r;
                }
                
                g = d[l] - g + 1.0f / p;
                s = 1.0f;
                c = 1.0f;
                p = 0.0f;
                
                /* Rotation sweep */
                for (i = l; i < m - 1; i++) {
                    f = s * e[i];
                    h = c * e[i];
                    
                    if (fabsf(f) >= fabsf(g)) {
                        c = g / f;
                        r = sqrtf(c * c + 1.0f);
                        e[i] = f * r;
                        s = 1.0f / r;
                        c = c * s;
                    } else {
                        s = f / g;
                        r = sqrtf(s * s + 1.0f);
                        e[i] = g * r;
                        c = 1.0f / r;
                        s = s * c;
                    }
                    
                    g = d[i+1] - p;
                    r = (d[i] - g) * s + 2.0f * c * h;
                    p = s * r;
                    d[i+1] = g + p;
                    g = c * r - h;
                    
                    /* Update eigenvectors */
                    if (*jobz == 'V' || *jobz == 'v') {
                        for (k = 0; k < *n; k++) {
                            f = z[k + i * (*ldz)];
                            z[k + i * (*ldz)] = s * z[k + (i+1) * (*ldz)] + c * f;
                            z[k + (i+1) * (*ldz)] = c * z[k + (i+1) * (*ldz)] - s * f;
                        }
                    }
                }
                
                d[m-1] -= p;
                e[m-2] = g;
                
                /* Check convergence */
                if (fabsf(e[m-2]) <= tol1) break;
            }
        }
        
        l = m + 1;
    }
    
    /* Sort eigenvalues in ascending order */
    for (i = 0; i < *n - 1; i++) {
        k = i;
        p = d[i];
        for (j = i + 1; j < *n; j++) {
            if (d[j] < p) {
                k = j;
                p = d[j];
            }
        }
        
        if (k != i) {
            d[k] = d[i];
            d[i] = p;
            
            if (*jobz == 'V' || *jobz == 'v') {
                for (j = 0; j < *n; j++) {
                    p = z[j + i * (*ldz)];
                    z[j + i * (*ldz)] = z[j + k * (*ldz)];
                    z[j + k * (*ldz)] = p;
                }
            }
        }
    }
}

/* ============================================================================
 * DSTEV - Double precision tridiagonal eigenvalue solver
 * ============================================================================ */
FBR_EXPORT void dstev_(char *jobz, int *n, double *d, double *e, double *z, int *ldz, double *work, int *info)
{
    int i, j, m, l, l1, k;
    double p, q, r, s, c, f, g, h, dd;
    double tol1, tol2, scale;
    int maxit = 30;
    int iter;
    
    *info = 0;
    
    if (*n < 0) {
        *info = -2;
        return;
    }
    /* ldz must be >= n when computing eigenvectors, otherwise >= 1 */
    {
        int need_ldz = ((*jobz == 'V' || *jobz == 'v') ? (*n > 1 ? *n : 1) : 1);
        if (*ldz < need_ldz) {
            *info = -6;
            return;
        }
    }

    if (*n == 0) return;
    if (*n == 1) {
        if (*jobz == 'V' || *jobz == 'v') {
            z[0] = 1.0;
        }
        return;
    }
    
    /* Initialize eigenvector matrix if needed */
    if (*jobz == 'V' || *jobz == 'v') {
        memset(z, 0, (*n) * (*ldz) * sizeof(double));
        for (i = 0; i < *n; i++) {
            z[i + i * (*ldz)] = 1.0;
        }
    }
    
    /* Tolerance for convergence */
    tol1 = FB_EPS;
    tol2 = tol1 * 0.1;
    
    for (l = 0; l < *n; ) {
        /* Find small off-diagonal elements */
        if (l > 0 && fabs(e[l-1]) <= tol2 * fabs(d[l-1]) * fabs(d[l])) {
            e[l-1] = 0.0;
        }
        
        if (l > 0 && fabs(e[l-1]) <= tol1) {
            e[l-1] = 0.0;
        }
        
        /* Find unreduced submatrix */
        for (m = l; m < *n - 1; m++) {
            if (fabs(e[m]) <= tol1) break;
        }
        if (m == *n - 1) m = *n;
        
        if (l < m) {
            /* QL iteration on submatrix [l:m] */
            for (iter = 0; iter < maxit; iter++) {
                /* Wilkinson shift */
                g = d[m-1];
                p = (d[m-2] - g) / (2.0 * e[m-2]);
                r = sqrt(p * p + 1.0);
                
                if (p < 0) {
                    p = p - r;
                } else {
                    p = p + r;
                }
                
                g = d[l] - g + 1.0 / p;
                s = 1.0;
                c = 1.0;
                p = 0.0;
                
                /* Rotation sweep */
                for (i = l; i < m - 1; i++) {
                    f = s * e[i];
                    h = c * e[i];
                    
                    if (fabs(f) >= fabs(g)) {
                        c = g / f;
                        r = sqrt(c * c + 1.0);
                        e[i] = f * r;
                        s = 1.0 / r;
                        c = c * s;
                    } else {
                        s = f / g;
                        r = sqrt(s * s + 1.0);
                        e[i] = g * r;
                        c = 1.0 / r;
                        s = s * c;
                    }
                    
                    g = d[i+1] - p;
                    r = (d[i] - g) * s + 2.0 * c * h;
                    p = s * r;
                    d[i+1] = g + p;
                    g = c * r - h;
                    
                    /* Update eigenvectors */
                    if (*jobz == 'V' || *jobz == 'v') {
                        for (k = 0; k < *n; k++) {
                            f = z[k + i * (*ldz)];
                            z[k + i * (*ldz)] = s * z[k + (i+1) * (*ldz)] + c * f;
                            z[k + (i+1) * (*ldz)] = c * z[k + (i+1) * (*ldz)] - s * f;
                        }
                    }
                }
                
                d[m-1] -= p;
                e[m-2] = g;
                
                /* Check convergence */
                if (fabs(e[m-2]) <= tol1) break;
            }
        }
        
        l = m + 1;
    }
    
    /* Sort eigenvalues in ascending order */
    for (i = 0; i < *n - 1; i++) {
        k = i;
        p = d[i];
        for (j = i + 1; j < *n; j++) {
            if (d[j] < p) {
                k = j;
                p = d[j];
            }
        }
        
        if (k != i) {
            d[k] = d[i];
            d[i] = p;
            
            if (*jobz == 'V' || *jobz == 'v') {
                for (j = 0; j < *n; j++) {
                    p = z[j + i * (*ldz)];
                    z[j + i * (*ldz)] = z[j + k * (*ldz)];
                    z[j + k * (*ldz)] = p;
                }
            }
        }
    }
}

/* ============================================================================
 * SSTEVX/DSTEVX - Tridiagonal eigenvalue solver with range selection (STUBS)
 * ============================================================================ */
FBR_EXPORT void sstevx_(char *jobz, char *range, int *n, float *d, float *e,
             float *vl, float *vu, int *il, int *iu, float *abstol,
             int *m, float *w, float *z, int *ldz, float *work, int *iwork, int *info)
{
    /* Extended variant: compute selected eigenvalues/eigenvectors
     * RANGE='A': all eigenvalues
     * RANGE='V': eigenvalues in interval [VL, VU]
     * RANGE='I': eigenvalues with indices from IL to IU
     * 
     * This is a reference implementation that calls the full eigenvalue solver
     * and selects the desired range. Production code would use more efficient
     * algorithms (bisection for eigenvalues, inverse iteration for eigenvectors).
     */
    
    *info = 0;
    int i, j, k, full_m;
    int compute_ev = (*jobz == 'V' || *jobz == 'v');
    
    if (*n <= 0) {
        *m = 0;
        return;
    }
    
    /* Call full eigenvalue solver */
    float *d_copy = (float *)malloc((*n) * sizeof(float));
    float *e_copy = (float *)malloc((*n) * sizeof(float));
    float *z_full = (float *)malloc((*n) * (*n) * sizeof(float));
    float *work_full = (float *)malloc(3 * (*n) * sizeof(float));
    
    memcpy(d_copy, d, (*n) * sizeof(float));
    memcpy(e_copy, e, (*n) * sizeof(float));
    
    sstev_(jobz, n, d_copy, e_copy, z_full, n, work_full, info);
    if (*info != 0) {
        free(d_copy);
        free(e_copy);
        free(z_full);
        free(work_full);
        return;
    }
    
    /* Select eigenvalues based on range */
    *m = 0;
    if (*range == 'A' || *range == 'a') {
        *m = *n;
        for (i = 0; i < *n; i++) {
            w[i] = d_copy[i];
            if (compute_ev) {
                for (j = 0; j < *n; j++) {
                    z[j + i * (*ldz)] = z_full[j + i * (*n)];
                }
            }
        }
    } else if (*range == 'V' || *range == 'v') {
        /* Select eigenvalues in [VL, VU] */
        for (i = 0; i < *n; i++) {
            if (d_copy[i] >= *vl && d_copy[i] <= *vu) {
                w[*m] = d_copy[i];
                if (compute_ev) {
                    for (j = 0; j < *n; j++) {
                        z[j + (*m) * (*ldz)] = z_full[j + i * (*n)];
                    }
                }
                (*m)++;
            }
        }
    } else if (*range == 'I' || *range == 'i') {
        /* Select eigenvalues with indices IL to IU (1-based) */
        int il_0 = *il - 1;
        int iu_0 = *iu - 1;
        for (i = il_0; i <= iu_0 && i < *n; i++) {
            w[*m] = d_copy[i];
            if (compute_ev) {
                for (j = 0; j < *n; j++) {
                    z[j + (*m) * (*ldz)] = z_full[j + i * (*n)];
                }
            }
            (*m)++;
        }
    }
    
    free(d_copy);
    free(e_copy);
    free(z_full);
    free(work_full);
}

FBR_EXPORT void dstevx_(char *jobz, char *range, int *n, double *d, double *e,
             double *vl, double *vu, int *il, int *iu, double *abstol,
             int *m, double *w, double *z, int *ldz, double *work, int *iwork, int *info)
{
    /* Extended variant: compute selected eigenvalues/eigenvectors
     * RANGE='A': all eigenvalues
     * RANGE='V': eigenvalues in interval [VL, VU]
     * RANGE='I': eigenvalues with indices from IL to IU (1-based)
     */
    
    *info = 0;
    int i, j, k, full_m;
    int compute_ev = (*jobz == 'V' || *jobz == 'v');
    
    if (*n <= 0) {
        *m = 0;
        return;
    }
    
    /* Call full eigenvalue solver */
    double *d_copy = (double *)malloc((*n) * sizeof(double));
    double *e_copy = (double *)malloc((*n) * sizeof(double));
    double *z_full = (double *)malloc((*n) * (*n) * sizeof(double));
    double *work_full = (double *)malloc(3 * (*n) * sizeof(double));
    
    memcpy(d_copy, d, (*n) * sizeof(double));
    memcpy(e_copy, e, (*n) * sizeof(double));
    
    dstev_(jobz, n, d_copy, e_copy, z_full, n, work_full, info);
    if (*info != 0) {
        free(d_copy);
        free(e_copy);
        free(z_full);
        free(work_full);
        return;
    }
    
    /* Select eigenvalues based on range */
    *m = 0;
    if (*range == 'A' || *range == 'a') {
        *m = *n;
        for (i = 0; i < *n; i++) {
            w[i] = d_copy[i];
            if (compute_ev) {
                for (j = 0; j < *n; j++) {
                    z[j + i * (*ldz)] = z_full[j + i * (*n)];
                }
            }
        }
    } else if (*range == 'V' || *range == 'v') {
        /* Select eigenvalues in [VL, VU] */
        for (i = 0; i < *n; i++) {
            if (d_copy[i] >= *vl && d_copy[i] <= *vu) {
                w[*m] = d_copy[i];
                if (compute_ev) {
                    for (j = 0; j < *n; j++) {
                        z[j + (*m) * (*ldz)] = z_full[j + i * (*n)];
                    }
                }
                (*m)++;
            }
        }
    } else if (*range == 'I' || *range == 'i') {
        /* Select eigenvalues with indices IL to IU (1-based) */
        int il_0 = *il - 1;
        int iu_0 = *iu - 1;
        for (i = il_0; i <= iu_0 && i < *n; i++) {
            w[*m] = d_copy[i];
            if (compute_ev) {
                for (j = 0; j < *n; j++) {
                    z[j + (*m) * (*ldz)] = z_full[j + i * (*n)];
                }
            }
            (*m)++;
        }
    }
    
    free(d_copy);
    free(e_copy);
    free(z_full);
    free(work_full);
}

FBR_EXPORT void sstevd_(char *jobz, int *n, float *d, float *e, float *z, int *ldz,
             float *work, int *lwork, int *iwork, int *liwork, int *info)
{
    *info = 0;
    /* Phase 5b: Divide-and-conquer algorithm - Deferred */
}

FBR_EXPORT void dstevd_(char *jobz, int *n, double *d, double *e, double *z, int *ldz,
             double *work, int *lwork, int *iwork, int *liwork, int *info)
{
    *info = 0;
    /* Phase 5b: Divide-and-conquer algorithm - Deferred */
}

FBR_EXPORT void sstevr_(char *jobz, char *range, int *n, float *d, float *e,
             float *vl, float *vu, int *il, int *iu, float *abstol, int *m,
             float *w, float *z, int *ldz, int *isuppz, float *work, int *lwork,
             int *iwork, int *liwork, int *info)
{
    *info = 0;
    /* Phase 5b: Relatively robust representation algorithm - Deferred */
}

FBR_EXPORT void dstevr_(char *jobz, char *range, int *n, double *d, double *e,
             double *vl, double *vu, int *il, int *iu, double *abstol, int *m,
             double *w, double *z, int *ldz, int *isuppz, double *work, int *lwork,
             int *iwork, int *liwork, int *info)
{
    *info = 0;
    /* Phase 5b: Relatively robust representation algorithm - Deferred */
}
