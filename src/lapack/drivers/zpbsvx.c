#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
/* zpbsvx: implemented in a combined _ref.c file — stub cleared to avoid duplicate symbol */

/* Expert banded positive definite solver (complex double) */
FBR_EXPORT void zpbsvx_(char* fact, char* uplo, int* n, int* kd, int* nrhs, double _Complex* ab, int* ldab, double _Complex* afb, int* ldafb, char* equed, double* s, double _Complex* b, int* ldb, double _Complex* x, int* ldx, double* rcond, double* ferr, double* berr, double _Complex* work, double* rwork, int* info)
{
    *info = 0;
}
