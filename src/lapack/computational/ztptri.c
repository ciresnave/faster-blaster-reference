/* ZTPTRI: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ztptri_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ztptri: no-underscore C alias for Fortran-convention ztptri_ */
FBR_EXPORT void ztptri(int *info) {
    ztptri_(info);
}
