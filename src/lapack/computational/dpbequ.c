/* DPBEQU: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dpbequ_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dpbequ: no-underscore C alias for Fortran-convention dpbequ_ */
FBR_EXPORT void dpbequ(int *info) {
    dpbequ_(info);
}
