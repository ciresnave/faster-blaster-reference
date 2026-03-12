/* ZPPTRI: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zpptri_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zpptri: no-underscore C alias for Fortran-convention zpptri_ */
FBR_EXPORT void zpptri(int *info) {
    zpptri_(info);
}
