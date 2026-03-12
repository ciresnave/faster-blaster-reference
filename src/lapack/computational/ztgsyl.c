/* ZTGSYL: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ztgsyl_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ztgsyl: no-underscore C alias for Fortran-convention ztgsyl_ */
FBR_EXPORT void ztgsyl(int *info) {
    ztgsyl_(info);
}
