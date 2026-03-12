/* DSYCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dsycon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dsycon: no-underscore C alias for Fortran-convention dsycon_ */
FBR_EXPORT void dsycon(int *info) {
    dsycon_(info);
}
