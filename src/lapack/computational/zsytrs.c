/* ZSYTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zsytrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zsytrs: no-underscore C alias for Fortran-convention zsytrs_ */
FBR_EXPORT void zsytrs(int *info) {
    zsytrs_(info);
}
