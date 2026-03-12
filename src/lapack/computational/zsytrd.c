/* ZSYTRD: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zsytrd_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zsytrd: no-underscore C alias for Fortran-convention zsytrd_ */
FBR_EXPORT void zsytrd(int *info) {
    zsytrd_(info);
}
