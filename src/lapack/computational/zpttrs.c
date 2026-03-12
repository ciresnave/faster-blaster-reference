/* ZPTTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zpttrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zpttrs: no-underscore C alias for Fortran-convention zpttrs_ */
FBR_EXPORT void zpttrs(int *info) {
    zpttrs_(info);
}
