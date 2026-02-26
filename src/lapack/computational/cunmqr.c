/* CUNMQR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cunmqr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cunmqr: no-underscore C alias for Fortran-convention cunmqr_ */
void cunmqr(int *info) {
    cunmqr_(info);
}
