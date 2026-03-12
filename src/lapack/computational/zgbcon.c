/* ZGBCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zgbcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgbcon: no-underscore C alias for Fortran-convention zgbcon_ */
FBR_EXPORT void zgbcon(int *info) {
    zgbcon_(info);
}
