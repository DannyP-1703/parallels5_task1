#ifndef UTILS_H
#define UTILS_H

#include <stdlib.h>

typedef struct SCRMatrix {
    size_t n;       // dims
    size_t *IA;     // size n + 1
    size_t *JA;     // size IA[n]
    double *A;      // size IA[n]
} Matrix;

void free_matrix(Matrix *mtx);
void print_matrix(Matrix *mtx, int verbose);

typedef struct SLAEResult {
    size_t dims;
    size_t iters_done;
    double *x;
    double res;
} SLAEResult;

void free_res(SLAEResult *res);
// void print_res(SLAEResult *res, int verbose);


#endif /* UTILS_H */
