/* ZSYTRI: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zsytri_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zsytri: no-underscore C alias for Fortran-convention zsytri_ */
FBR_EXPORT void zsytri(int *info) {
    zsytri_(info);
}
