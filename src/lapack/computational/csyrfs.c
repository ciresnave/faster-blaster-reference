/* CSYRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void csyrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* csyrfs: no-underscore C alias for Fortran-convention csyrfs_ */
FBR_EXPORT void csyrfs(int *info) {
    csyrfs_(info);
}
