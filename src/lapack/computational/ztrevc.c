/* ZTREVC: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void ztrevc_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ztrevc: no-underscore C alias for Fortran-convention ztrevc_ */
void ztrevc(int *info) {
    ztrevc_(info);
}
