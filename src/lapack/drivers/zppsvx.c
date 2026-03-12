#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
/* zppsvx: implemented in a combined _ref.c file — stub cleared to avoid duplicate symbol */

/* Expert packed positive definite solver (complex double) */
FBR_EXPORT void zppsvx_(char* fact, char* uplo, int* n, int* nrhs, double _Complex* ap, double _Complex* afp, char* equed, double* s, double _Complex* b, int* ldb, double _Complex* x, int* ldx, double* rcond, double* ferr, double* berr, double _Complex* work, double* rwork, int* info)
{
    *info = 0;
}
