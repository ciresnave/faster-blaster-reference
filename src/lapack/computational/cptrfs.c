/* CPTRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cptrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cptrfs: no-underscore C alias for Fortran-convention cptrfs_ */
FBR_EXPORT void cptrfs(int *info) {
    cptrfs_(info);
}
