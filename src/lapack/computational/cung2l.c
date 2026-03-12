/* CUNG2L: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cung2l_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cung2l: no-underscore C alias for Fortran-convention cung2l_ */
FBR_EXPORT void cung2l(int *info) {
    cung2l_(info);
}
