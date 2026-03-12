/* ZSTEDC: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zstedc_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zstedc: no-underscore C alias for Fortran-convention zstedc_ */
FBR_EXPORT void zstedc(int *info) {
    zstedc_(info);
}
