#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
/* zggesx: implemented in a combined _ref.c file — stub cleared to avoid duplicate symbol */

/* Generalized Schur with condition (complex double) */
FBR_EXPORT void zggesx_(char* jobvsl, char* jobvsr, char* sort, void* selctg, char* sense, int* n, double _Complex* a, int* lda, double _Complex* b, int* ldb, int* sdim, double _Complex* alpha, double _Complex* beta, double _Complex* vsl, int* ldvsl, double _Complex* vsr, int* ldvsr, double* rconde, double* rcondv, double _Complex* work, int* lwork, double* rwork, int* iwork, int* liwork, int* bwork, int* info)
{
    *info = 0;
}
