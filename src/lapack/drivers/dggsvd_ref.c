#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
FBR_EXPORT int dggsvd_ref(char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, double *a, int lda, double *b, int ldb,
               double *alpha, double *beta, double *u, int ldu, double *v, int ldv, double *q, int ldq, double *work, int lwork, 
               int *iwork, int *info);

/* DGGSVD - Double-precision generalized singular value decomposition (STUB) */
FBR_EXPORT int dggsvd_ref(char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, double *a, int lda, double *b, int ldb,
               double *alpha, double *beta, double *u, int ldu, double *v, int ldv, double *q, int ldq, double *work, int lwork, 
               int *iwork, int *info)
{
    int i, j, status;
    
    *info = 0;
    *k = 0;
    *l = 0;
    
    if (lwork < 3*n) {
        *info = -12;
    }
    
    return *info;
}


