/* SBDSDC: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void sbdsdc_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sbdsdc: no-underscore C alias for Fortran-convention sbdsdc_ */
FBR_EXPORT void sbdsdc(int *info) {
    sbdsdc_(info);
}
