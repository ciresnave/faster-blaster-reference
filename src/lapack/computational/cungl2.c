/* CUNGL2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cungl2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cungl2: no-underscore C alias for Fortran-convention cungl2_ */
FBR_EXPORT void cungl2(int *info) {
    cungl2_(info);
}
