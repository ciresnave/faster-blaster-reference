#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
FBR_EXPORT int cggsvd_ref(char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, float _Complex *a, int lda, float _Complex *b, int ldb,
               float *alpha, float *beta, float _Complex *u, int ldu, float _Complex *v, int ldv, float _Complex *q, int ldq, 
               float _Complex *work, int lwork, float *rwork, int *iwork, int *info);

/* CGGSVD - Complex single-precision generalized singular value decomposition (STUB) */
FBR_EXPORT int cggsvd_ref(char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, float _Complex *a, int lda, float _Complex *b, int ldb,
               float *alpha, float *beta, float _Complex *u, int ldu, float _Complex *v, int ldv, float _Complex *q, int ldq, 
               float _Complex *work, int lwork, float *rwork, int *iwork, int *info)
{
    int i, j, status;
    
    *info = 0;
    *k = 0;
    *l = 0;
    
    if (lwork < 3*n) {
        *info = -13;
    }
    
    return *info;
}


