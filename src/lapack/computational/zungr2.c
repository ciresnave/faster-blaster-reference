/* ZUNGR2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zungr2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zungr2: no-underscore C alias for Fortran-convention zungr2_ */
FBR_EXPORT void zungr2(int *info) {
    zungr2_(info);
}
