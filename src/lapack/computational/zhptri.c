/* ZHPTRI: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zhptri_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zhptri: no-underscore C alias for Fortran-convention zhptri_ */
FBR_EXPORT void zhptri(int *info) {
    zhptri_(info);
}
