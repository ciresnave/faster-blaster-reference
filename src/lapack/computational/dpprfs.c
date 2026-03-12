/* DPPRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dpprfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dpprfs: no-underscore C alias for Fortran-convention dpprfs_ */
FBR_EXPORT void dpprfs(int *info) {
    dpprfs_(info);
}
