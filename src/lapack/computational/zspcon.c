/* ZSPCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zspcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zspcon: no-underscore C alias for Fortran-convention zspcon_ */
FBR_EXPORT void zspcon(int *info) {
    zspcon_(info);
}
