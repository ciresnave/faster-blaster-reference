/* DTGSJA: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dtgsja_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dtgsja: no-underscore C alias for Fortran-convention dtgsja_ */
FBR_EXPORT void dtgsja(int *info) {
    dtgsja_(info);
}
