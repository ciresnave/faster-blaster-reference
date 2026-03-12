/* DBDSDC: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dbdsdc_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dbdsdc: no-underscore C alias for Fortran-convention dbdsdc_ */
FBR_EXPORT void dbdsdc(int *info) {
    dbdsdc_(info);
}
