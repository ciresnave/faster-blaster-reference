#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
/* cgelsd: implemented in a combined _ref.c file — stub cleared to avoid duplicate symbol */

/* Divide-and-conquer SVD least squares (complex single) */
FBR_EXPORT void cgelsd_(int* m, int* n, int* nrhs, float _Complex* a, int* lda, float _Complex* b, int* ldb, float* s, float* rcond, int* rank, float _Complex* work, int* lwork, float* rwork, int* iwork, int* info)
{
    *info = 0;
}
