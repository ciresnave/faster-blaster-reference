/* DGGHRD: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dgghrd_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dgghrd: no-underscore C alias for Fortran-convention dgghrd_ */
FBR_EXPORT void dgghrd(int *info) {
    dgghrd_(info);
}
