/* SGGHRD: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void sgghrd_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sgghrd: no-underscore C alias for Fortran-convention sgghrd_ */
FBR_EXPORT void sgghrd(int *info) {
    sgghrd_(info);
}
