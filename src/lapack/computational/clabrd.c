/* CLABRD: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void clabrd_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* clabrd: no-underscore C alias for Fortran-convention clabrd_ */
FBR_EXPORT void clabrd(int *info) {
    clabrd_(info);
}
