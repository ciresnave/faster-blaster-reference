/* ZGEHRD: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zgehrd_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgehrd: no-underscore C alias for Fortran-convention zgehrd_ */
FBR_EXPORT void zgehrd(int *info) {
    zgehrd_(info);
}
