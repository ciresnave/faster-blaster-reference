/* ZGERFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zgerfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgerfs: no-underscore C alias for Fortran-convention zgerfs_ */
FBR_EXPORT void zgerfs(int *info) {
    zgerfs_(info);
}
