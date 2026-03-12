/* ZSPTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zsptrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zsptrf: no-underscore C alias for Fortran-convention zsptrf_ */
FBR_EXPORT void zsptrf(int *info) {
    zsptrf_(info);
}
