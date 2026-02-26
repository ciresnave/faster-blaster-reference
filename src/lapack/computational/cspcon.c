/* CSPCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cspcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cspcon: no-underscore C alias for Fortran-convention cspcon_ */
void cspcon(int *info) {
    cspcon_(info);
}
