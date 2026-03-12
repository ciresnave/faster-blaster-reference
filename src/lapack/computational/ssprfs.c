/* SSPRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ssprfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ssprfs: no-underscore C alias for Fortran-convention ssprfs_ */
FBR_EXPORT void ssprfs(int *info) {
    ssprfs_(info);
}
