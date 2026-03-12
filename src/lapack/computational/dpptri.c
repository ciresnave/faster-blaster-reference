/* DPPTRI: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dpptri_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dpptri: no-underscore C alias for Fortran-convention dpptri_ */
FBR_EXPORT void dpptri(int *info) {
    dpptri_(info);
}
