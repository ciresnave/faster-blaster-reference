/* DTRRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dtrrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dtrrfs: no-underscore C alias for Fortran-convention dtrrfs_ */
FBR_EXPORT void dtrrfs(int *info) {
    dtrrfs_(info);
}
