/* CUNGQL: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cungql_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cungql: no-underscore C alias for Fortran-convention cungql_ */
FBR_EXPORT void cungql(int *info) {
    cungql_(info);
}
