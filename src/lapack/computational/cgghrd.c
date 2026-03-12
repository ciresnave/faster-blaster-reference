/* CGGHRD: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cgghrd_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgghrd: no-underscore C alias for Fortran-convention cgghrd_ */
FBR_EXPORT void cgghrd(int *info) {
    cgghrd_(info);
}
