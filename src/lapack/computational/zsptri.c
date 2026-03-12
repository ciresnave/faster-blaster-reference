/* ZSPTRI: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zsptri_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zsptri: no-underscore C alias for Fortran-convention zsptri_ */
FBR_EXPORT void zsptri(int *info) {
    zsptri_(info);
}
