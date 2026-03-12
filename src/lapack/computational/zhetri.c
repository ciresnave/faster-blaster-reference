/* ZHETRI: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zhetri_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zhetri: no-underscore C alias for Fortran-convention zhetri_ */
FBR_EXPORT void zhetri(int *info) {
    zhetri_(info);
}
