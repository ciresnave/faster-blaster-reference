/* CPPTRI: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cpptri_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cpptri: no-underscore C alias for Fortran-convention cpptri_ */
FBR_EXPORT void cpptri(int *info) {
    cpptri_(info);
}
