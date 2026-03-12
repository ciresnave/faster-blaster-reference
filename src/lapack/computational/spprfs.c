/* SPPRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void spprfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* spprfs: no-underscore C alias for Fortran-convention spprfs_ */
FBR_EXPORT void spprfs(int *info) {
    spprfs_(info);
}
