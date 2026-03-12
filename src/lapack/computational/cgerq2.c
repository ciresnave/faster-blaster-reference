/* CGERQ2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cgerq2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgerq2: no-underscore C alias for Fortran-convention cgerq2_ */
FBR_EXPORT void cgerq2(int *info) {
    cgerq2_(info);
}
