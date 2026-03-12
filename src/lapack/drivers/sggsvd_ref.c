#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
FBR_EXPORT int sggsvd_ref(char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, float *a, int lda, float *b, int ldb,
               float *alpha, float *beta, float *u, int ldu, float *v, int ldv, float *q, int ldq, float *work, int lwork, 
               int *iwork, int *info);

/* SGGSVD - Single-precision generalized singular value decomposition (STUB) */
FBR_EXPORT int sggsvd_ref(char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, float *a, int lda, float *b, int ldb,
               float *alpha, float *beta, float *u, int ldu, float *v, int ldv, float *q, int ldq, float *work, int lwork, 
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


