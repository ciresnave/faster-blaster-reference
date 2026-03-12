/* CTBCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ctbcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ctbcon: no-underscore C alias for Fortran-convention ctbcon_ */
FBR_EXPORT void ctbcon(int *info) {
    ctbcon_(info);
}
