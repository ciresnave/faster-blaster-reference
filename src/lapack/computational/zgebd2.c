/* ZGEBD2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zgebd2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgebd2: no-underscore C alias for Fortran-convention zgebd2_ */
FBR_EXPORT void zgebd2(int *info) {
    zgebd2_(info);
}
