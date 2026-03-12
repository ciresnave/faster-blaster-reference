/* DTGSY2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dtgsy2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dtgsy2: no-underscore C alias for Fortran-convention dtgsy2_ */
FBR_EXPORT void dtgsy2(int *info) {
    dtgsy2_(info);
}
