/* ZPPCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zppcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zppcon: no-underscore C alias for Fortran-convention zppcon_ */
FBR_EXPORT void zppcon(int *info) {
    zppcon_(info);
}
