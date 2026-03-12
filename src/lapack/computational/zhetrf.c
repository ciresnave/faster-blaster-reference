/* ZHETRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zhetrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zhetrf: no-underscore C alias for Fortran-convention zhetrf_ */
FBR_EXPORT void zhetrf(int *info) {
    zhetrf_(info);
}
