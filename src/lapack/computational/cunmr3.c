/* CUNMR3: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cunmr3_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cunmr3: no-underscore C alias for Fortran-convention cunmr3_ */
FBR_EXPORT void cunmr3(int *info) {
    cunmr3_(info);
}
