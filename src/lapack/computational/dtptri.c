/* DTPTRI: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dtptri_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dtptri: no-underscore C alias for Fortran-convention dtptri_ */
FBR_EXPORT void dtptri(int *info) {
    dtptri_(info);
}
