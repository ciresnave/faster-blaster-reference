/* CPPCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cppcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cppcon: no-underscore C alias for Fortran-convention cppcon_ */
FBR_EXPORT void cppcon(int *info) {
    cppcon_(info);
}
