/* CHETRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void chetrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* chetrs: no-underscore C alias for Fortran-convention chetrs_ */
FBR_EXPORT void chetrs(int *info) {
    chetrs_(info);
}
