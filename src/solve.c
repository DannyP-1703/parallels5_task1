#include "solve.h"
#include "utils.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static double dot(size_t n, const double *a, const double *b) {
    double s = 0.0;
    for (size_t i = 0; i < n; ++i)
        s += a[i] * b[i];
    return s;
}

static void spmv(const Matrix *mtx, const double *vec, double *res) {
    for (size_t i = 0; i < mtx->n; ++i) {
        double sum = 0.0;
        for (size_t j = mtx->IA[i]; j < mtx->IA[i + 1]; ++j) {
            sum += mtx->A[j] * vec[mtx->JA[j]];
        }
        res[i] = sum;
    }
}

static void axpy(size_t n, double alpha, const double *x, const double *y, double *res) {
    for (size_t i = 0; i < n; ++i)
        res[i] = y[i] + alpha * x[i];
}

static void copy_vec(size_t n, const double *src, double *dst) {
    memcpy(dst, src, n * sizeof(double));
}

static void fill_vec(size_t n, double val, double *v) {
    for (size_t i = 0; i < n; ++i)
        v[i] = val;
}

static double norm2(size_t n, const double *v) {
    return sqrt(dot(n, v, v));
}

SLAEResult *solve(Matrix *mtx, double *b, double eps, size_t maxit) {
    if (!mtx || !b || eps <= 0.0)
        return NULL;
    size_t N = mtx->n;

    double *x = (double *)malloc(N * sizeof(double));
    double *r = (double *)malloc(N * sizeof(double));
    double *z = (double *)malloc(N * sizeof(double));
    double *p = (double *)malloc(N * sizeof(double));
    double *q = (double *)malloc(N * sizeof(double));

    Matrix *minv = (Matrix *)malloc(sizeof(Matrix));
    minv->IA = (size_t *)malloc((N + 1) * sizeof(size_t));
    minv->JA = (size_t *)malloc(N * sizeof(size_t));
    minv->A = (double *)malloc(N * sizeof(double));

    if (!x || !r || !z || !p || !q || !minv || !minv->IA || !minv->JA || !minv->A) {
        free(x);
        free(r);
        free(z);
        free(p);
        free(q);
        free_matrix(minv);
        return NULL;
    }

    /* build M inversed */
    minv->n = N;
    minv->IA[N] = N;
    for (size_t r = 0; r < N; ++r) {
        minv->IA[r] = r;
        for (size_t k = mtx->IA[r]; k < mtx->IA[r + 1]; ++k) {
            if (mtx->JA[k] == r) {
                minv->JA[r] = r;
                minv->A[r] = 1.0 / mtx->A[k];
                break;
            }
        }
    }

    // x0 = 0, r0 = b
    copy_vec(N, b, r);
    fill_vec(N, 0.0, x);

    size_t k = 0;
    double rho = 0.0;
    double rho_prev = 0.0;
    double res_norm = 0.0;
    do {
        k += 1;
        spmv(minv, r, z);   // z = M^-1 * r
        rho = dot(N, r, z); // pho = (r, z)
        rho_prev = rho;
        if (k == 1) {
            copy_vec(N, z, p); // p = z
        } else {
            axpy(N, rho / rho_prev, p, z, p); // p = z + beta*p
        }

        spmv(mtx, p, q);                   // q = A * p
        double alpha = rho / dot(N, p, q); // alpha = pho / (p, q)
        axpy(N, alpha, p, x, x);           // x = x + alpha * p
        axpy(N, -alpha, q, r, r);          // r = r - alpha * q

        // residual norm
        res_norm = norm2(N, r);
        printf("== Iteration %zu | residual %e == \n", k, res_norm);
    } while (rho > eps * eps && k < maxit);

    /* prepare result */
    SLAEResult *res = (SLAEResult *)malloc(sizeof(SLAEResult));
    if (!res) {
        free(x);
        free(r);
        free(z);
        free(p);
        free(q);
        free_matrix(minv);
        return NULL;
    }
    res->dims = N;
    res->iters_done = k;
    res->x = x;
    res->res = res_norm;

    free(r);
    free(z);
    free(p);
    free(q);
    free_matrix(minv);

    return res;
}
