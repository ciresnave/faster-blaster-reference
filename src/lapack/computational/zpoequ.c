/* ZPOEQU: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zpoequ_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zpoequ: no-underscore C alias for Fortran-convention zpoequ_ */
FBR_EXPORT void zpoequ(int *info) {
    zpoequ_(info);
}
