/* ZTGSNA: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ztgsna_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ztgsna: no-underscore C alias for Fortran-convention ztgsna_ */
FBR_EXPORT void ztgsna(int *info) {
    ztgsna_(info);
}
