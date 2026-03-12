/* ZUNGHR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zunghr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zunghr: no-underscore C alias for Fortran-convention zunghr_ */
FBR_EXPORT void zunghr(int *info) {
    zunghr_(info);
}
