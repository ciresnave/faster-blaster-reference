/* DLABRD: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dlabrd_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dlabrd: no-underscore C alias for Fortran-convention dlabrd_ */
FBR_EXPORT void dlabrd(int *info) {
    dlabrd_(info);
}
