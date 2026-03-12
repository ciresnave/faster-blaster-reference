/* CGTRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cgtrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgtrfs: no-underscore C alias for Fortran-convention cgtrfs_ */
FBR_EXPORT void cgtrfs(int *info) {
    cgtrfs_(info);
}
