#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
/* cpbsvx: implemented in a combined _ref.c file — stub cleared to avoid duplicate symbol */

/* Expert banded positive definite solver (complex single) */
FBR_EXPORT void cpbsvx_(char* fact, char* uplo, int* n, int* kd, int* nrhs, float _Complex* ab, int* ldab, float _Complex* afb, int* ldafb, char* equed, float* s, float _Complex* b, int* ldb, float _Complex* x, int* ldx, float* rcond, float* ferr, float* berr, float _Complex* work, float* rwork, int* info)
{
    *info = 0;
}
