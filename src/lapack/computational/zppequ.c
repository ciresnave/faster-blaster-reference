/* ZPPEQU: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zppequ_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zppequ: no-underscore C alias for Fortran-convention zppequ_ */
FBR_EXPORT void zppequ(int *info) {
    zppequ_(info);
}
