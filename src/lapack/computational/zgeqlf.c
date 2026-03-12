/* ZGEQLF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zgeqlf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgeqlf: no-underscore C alias for Fortran-convention zgeqlf_ */
FBR_EXPORT void zgeqlf(int *info) {
    zgeqlf_(info);
}
