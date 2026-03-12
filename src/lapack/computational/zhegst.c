/* ZHEGST: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zhegst_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zhegst: no-underscore C alias for Fortran-convention zhegst_ */
FBR_EXPORT void zhegst(int *info) {
    zhegst_(info);
}
