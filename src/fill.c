#include "fill.h"
#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <stdio.h>

#define COEF 1.234

static double lhs_func(size_t i, size_t j) {
    return cos((double)i * j + i + j);
}

static double rhs_func(size_t i) {
    return sin((double)i);
}

double *fill(Matrix *mtx) {
    if (!mtx)
        return NULL;

    size_t N = mtx->n;
    size_t non_zero = mtx->IA[N];

    mtx->A = (double *)calloc(non_zero, sizeof(double));
    double *b = (double *)malloc(N * sizeof(double));

    if (!mtx->A || !b) {
        free(mtx->A);
        free(b);
        return NULL;
    }

    for (size_t r = 0; r < N; ++r) {
        double sum_non_diag = 0.0;
        size_t diag_idx = non_zero;

        for (size_t k = mtx->IA[r]; k < mtx->IA[r + 1]; ++k) {
            size_t c = mtx->JA[k];
            if (c == r) {
                diag_idx = k;
                continue;
            }
            double val = lhs_func(r, c);
            mtx->A[k] = val;
            sum_non_diag += fabs(val);
        }

        if (diag_idx != non_zero) {
            mtx->A[diag_idx] = COEF * sum_non_diag;
        } else {
            fprintf(stderr, "Bad matrix, zero diagonal element at row %zu\n", r);
            exit(2);
        }

        b[r] = rhs_func(r);
    }

    return b;
}
