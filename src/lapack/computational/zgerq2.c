/* ZGERQ2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zgerq2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgerq2: no-underscore C alias for Fortran-convention zgerq2_ */
FBR_EXPORT void zgerq2(int *info) {
    zgerq2_(info);
}
