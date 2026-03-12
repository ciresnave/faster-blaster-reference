/* CTRRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ctrrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ctrrfs: no-underscore C alias for Fortran-convention ctrrfs_ */
FBR_EXPORT void ctrrfs(int *info) {
    ctrrfs_(info);
}
