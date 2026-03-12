/* CTGSEN: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ctgsen_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ctgsen: no-underscore C alias for Fortran-convention ctgsen_ */
FBR_EXPORT void ctgsen(int *info) {
    ctgsen_(info);
}
