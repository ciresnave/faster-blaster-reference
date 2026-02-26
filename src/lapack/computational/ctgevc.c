/* CTGEVC: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void ctgevc_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ctgevc: no-underscore C alias for Fortran-convention ctgevc_ */
void ctgevc(int *info) {
    ctgevc_(info);
}
