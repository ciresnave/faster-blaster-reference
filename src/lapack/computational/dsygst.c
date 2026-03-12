/* DSYGST: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dsygst_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dsygst: no-underscore C alias for Fortran-convention dsygst_ */
FBR_EXPORT void dsygst(int *info) {
    dsygst_(info);
}
