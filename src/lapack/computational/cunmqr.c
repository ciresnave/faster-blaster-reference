/* CUNMQR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cunmqr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cunmqr: no-underscore C alias for Fortran-convention cunmqr_ */
FBR_EXPORT void cunmqr(int *info) {
    cunmqr_(info);
}
