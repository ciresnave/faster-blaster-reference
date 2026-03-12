/* ZHPTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zhptrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zhptrs: no-underscore C alias for Fortran-convention zhptrs_ */
FBR_EXPORT void zhptrs(int *info) {
    zhptrs_(info);
}
