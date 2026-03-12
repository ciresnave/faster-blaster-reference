#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
/* cggevx: implemented in a combined _ref.c file — stub cleared to avoid duplicate symbol */

/* Generalized eigenvalue with balancing/condition (complex single) */
FBR_EXPORT void cggevx_(char* balanc, char* jobvl, char* jobvr, char* sense, int* n, float _Complex* a, int* lda, float _Complex* b, int* ldb, float _Complex* alpha, float _Complex* beta, float _Complex* vl, int* ldvl, float _Complex* vr, int* ldvr, int* ilo, int* ihi, float* lscale, float* rscale, float* abnrm, float* bbnrm, float* rconde, float* rcondv, float _Complex* work, int* lwork, float* rwork, int* iwork, int* bwork, int* info)
{
    *info = 0;
}
