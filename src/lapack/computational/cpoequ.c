/* CPOEQU: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cpoequ_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cpoequ: no-underscore C alias for Fortran-convention cpoequ_ */
FBR_EXPORT void cpoequ(int *info) {
    cpoequ_(info);
}
