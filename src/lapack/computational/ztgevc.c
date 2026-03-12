/* ZTGEVC: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ztgevc_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ztgevc: no-underscore C alias for Fortran-convention ztgevc_ */
FBR_EXPORT void ztgevc(int *info) {
    ztgevc_(info);
}
