/* CSTEIN: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cstein_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cstein: no-underscore C alias for Fortran-convention cstein_ */
FBR_EXPORT void cstein(int *info) {
    cstein_(info);
}
