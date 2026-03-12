/* CSPTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void csptrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* csptrs: no-underscore C alias for Fortran-convention csptrs_ */
FBR_EXPORT void csptrs(int *info) {
    csptrs_(info);
}
