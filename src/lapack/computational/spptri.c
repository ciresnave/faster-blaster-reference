/* SPPTRI: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void spptri_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* spptri: no-underscore C alias for Fortran-convention spptri_ */
FBR_EXPORT void spptri(int *info) {
    spptri_(info);
}
