/* ZLABRD: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zlabrd_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zlabrd: no-underscore C alias for Fortran-convention zlabrd_ */
FBR_EXPORT void zlabrd(int *info) {
    zlabrd_(info);
}
