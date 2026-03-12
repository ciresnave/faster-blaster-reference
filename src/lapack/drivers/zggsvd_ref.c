#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
FBR_EXPORT int zggsvd_ref(char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, double _Complex *a, int lda, double _Complex *b, int ldb,
               double *alpha, double *beta, double _Complex *u, int ldu, double _Complex *v, int ldv, double _Complex *q, int ldq, 
               double _Complex *work, int lwork, double *rwork, int *iwork, int *info);

/* ZGGSVD - Complex double-precision generalized singular value decomposition (STUB) */
FBR_EXPORT int zggsvd_ref(char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, double _Complex *a, int lda, double _Complex *b, int ldb,
               double *alpha, double *beta, double _Complex *u, int ldu, double _Complex *v, int ldv, double _Complex *q, int ldq, 
               double _Complex *work, int lwork, double *rwork, int *iwork, int *info)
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


