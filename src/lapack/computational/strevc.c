/* STREVC: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void strevc_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* strevc: no-underscore C alias for Fortran-convention strevc_ */
void strevc(int *info) {
    strevc_(info);
}
