/* ZGELQ2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zgelq2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgelq2: no-underscore C alias for Fortran-convention zgelq2_ */
FBR_EXPORT void zgelq2(int *info) {
    zgelq2_(info);
}
