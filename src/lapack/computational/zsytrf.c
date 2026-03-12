/* ZSYTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zsytrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zsytrf: no-underscore C alias for Fortran-convention zsytrf_ */
FBR_EXPORT void zsytrf(int *info) {
    zsytrf_(info);
}
