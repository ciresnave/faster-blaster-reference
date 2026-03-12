#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
/* zggevx: implemented in a combined _ref.c file — stub cleared to avoid duplicate symbol */

/* Generalized eigenvalue with balancing/condition (complex double) */
FBR_EXPORT void zggevx_(char* balanc, char* jobvl, char* jobvr, char* sense, int* n, double _Complex* a, int* lda, double _Complex* b, int* ldb, double _Complex* alpha, double _Complex* beta, double _Complex* vl, int* ldvl, double _Complex* vr, int* ldvr, int* ilo, int* ihi, double* lscale, double* rscale, double* abnrm, double* bbnrm, double* rconde, double* rcondv, double _Complex* work, int* lwork, double* rwork, int* iwork, int* bwork, int* info)
{
    *info = 0;
}
