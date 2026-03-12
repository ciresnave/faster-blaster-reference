/* SGELQ2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void sgelq2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sgelq2: no-underscore C alias for Fortran-convention sgelq2_ */
FBR_EXPORT void sgelq2(int *info) {
    sgelq2_(info);
}
