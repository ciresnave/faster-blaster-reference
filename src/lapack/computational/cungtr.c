/* CUNGTR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cungtr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cungtr: no-underscore C alias for Fortran-convention cungtr_ */
FBR_EXPORT void cungtr(int *info) {
    cungtr_(info);
}
