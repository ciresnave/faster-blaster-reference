/* DPPCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dppcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dppcon: no-underscore C alias for Fortran-convention dppcon_ */
FBR_EXPORT void dppcon(int *info) {
    dppcon_(info);
}
