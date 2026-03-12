/* ZSYRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zsyrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zsyrfs: no-underscore C alias for Fortran-convention zsyrfs_ */
FBR_EXPORT void zsyrfs(int *info) {
    zsyrfs_(info);
}
