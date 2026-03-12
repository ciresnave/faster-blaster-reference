/* ZHPCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zhpcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zhpcon: no-underscore C alias for Fortran-convention zhpcon_ */
FBR_EXPORT void zhpcon(int *info) {
    zhpcon_(info);
}
