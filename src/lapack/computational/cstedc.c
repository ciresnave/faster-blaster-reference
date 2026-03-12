/* CSTEDC: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cstedc_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cstedc: no-underscore C alias for Fortran-convention cstedc_ */
FBR_EXPORT void cstedc(int *info) {
    cstedc_(info);
}
