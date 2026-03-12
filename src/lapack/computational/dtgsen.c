/* DTGSEN: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dtgsen_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dtgsen: no-underscore C alias for Fortran-convention dtgsen_ */
FBR_EXPORT void dtgsen(int *info) {
    dtgsen_(info);
}
