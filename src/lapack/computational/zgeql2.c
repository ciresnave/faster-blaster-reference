/* ZGEQL2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zgeql2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgeql2: no-underscore C alias for Fortran-convention zgeql2_ */
FBR_EXPORT void zgeql2(int *info) {
    zgeql2_(info);
}
