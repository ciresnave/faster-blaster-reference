/* ZUNGQL: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zungql_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zungql: no-underscore C alias for Fortran-convention zungql_ */
FBR_EXPORT void zungql(int *info) {
    zungql_(info);
}
