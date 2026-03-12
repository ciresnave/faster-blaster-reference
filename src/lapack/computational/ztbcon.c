/* ZTBCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ztbcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ztbcon: no-underscore C alias for Fortran-convention ztbcon_ */
FBR_EXPORT void ztbcon(int *info) {
    ztbcon_(info);
}
