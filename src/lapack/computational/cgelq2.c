/* CGELQ2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cgelq2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgelq2: no-underscore C alias for Fortran-convention cgelq2_ */
FBR_EXPORT void cgelq2(int *info) {
    cgelq2_(info);
}
