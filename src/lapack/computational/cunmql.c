/* CUNMQL: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cunmql_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cunmql: no-underscore C alias for Fortran-convention cunmql_ */
void cunmql(int *info) {
    cunmql_(info);
}
