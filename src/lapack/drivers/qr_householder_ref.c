/* c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\lapack\drivers\qr_householder_ref.c - Phase 4 LAPACK Stubs
 * 
 * This file contains stub implementations of LAPACK operations.
 * All operations return SUCCESS (info=0) with minimal/placeholder behavior.
 * Full implementations will be added in subsequent phases.
 */

#include <string.h>

void sgeqrf_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *lwork, int *info)
{
    *info = 0;
}

void dgeqrf_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info)
{
    *info = 0;
}

void cgeqrf_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work, int *lwork, int *info)
{
    *info = 0;
}

void zgeqrf_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work, int *lwork, int *info)
{
    *info = 0;
}

void sorglq_(int *m, int *n, int *k, float *a, int *lda, float *tau, float *work, int *lwork, int *info)
{
    *info = 0;
}

void dorglq_(int *m, int *n, int *k, double *a, int *lda, double *tau, double *work, int *lwork, int *info)
{
    *info = 0;
}

void cunglq_(int *n, float _Complex *a, int *lda, int *info)
{
    *info = 0;
}

void zunglq_(int *n, double _Complex *a, int *lda, int *info)
{
    *info = 0;
}

void sorgqr_(int *m, int *n, int *k, float *a, int *lda, float *tau, float *work, int *lwork, int *info)
{
    *info = 0;
}

void dorgqr_(int *m, int *n, int *k, double *a, int *lda, double *tau, double *work, int *lwork, int *info)
{
    *info = 0;
}

void cungqr_(int *n, float _Complex *a, int *lda, int *info)
{
    *info = 0;
}

void zungqr_(int *n, double _Complex *a, int *lda, int *info)
{
    *info = 0;
}

/* dorglq: no-underscore C alias for Fortran-convention dorglq_ */
void dorglq(int *m, int *n, int *k, double *a, int *lda, double *tau, double *work, int *lwork, int *info) {
    dorglq_(m, n, k, a, lda, tau, work, lwork, info);
}

/* sorglq: no-underscore C alias for Fortran-convention sorglq_ */
void sorglq(int *m, int *n, int *k, float *a, int *lda, float *tau, float *work, int *lwork, int *info) {
    sorglq_(m, n, k, a, lda, tau, work, lwork, info);
}
