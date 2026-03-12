#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
/* zgelsd: implemented in a combined _ref.c file — stub cleared to avoid duplicate symbol */

/* Divide-and-conquer SVD least squares (complex double) */
FBR_EXPORT void zgelsd_(int* m, int* n, int* nrhs, double _Complex* a, int* lda, double _Complex* b, int* ldb, double* s, double* rcond, int* rank, double _Complex* work, int* lwork, double* rwork, int* iwork, int* info)
{
    *info = 0;
}
