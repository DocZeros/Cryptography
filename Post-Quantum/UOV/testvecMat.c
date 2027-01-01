#include <assert.h>
#include <stdio.h>
#include <stdint.h>
#include "tables.h"
#include "vecMat.h"

/* Brute-force reference: computes sum_{r,c} x[r] * Q[r,c] * x[c] */
static uint8_t denseQuadEval(const galField *g, const galFieldMat *Q,
                             const galFieldVec *x) {
    uint8_t acc = 0u;
    for (size_t r = 0; r < Q->row; r++) {
        uint8_t xr = x->elem[r];
        if (xr == 0u) continue;
        const uint8_t *rp = Q->elem + (r * Q->jump);
        for (size_t c = 0; c < Q->col; c++) {
            uint8_t xc = x->elem[c];
            if (xc == 0u) continue;
            uint8_t term = gfTabMul(g, rp[c], gfTabMul(g, xr, xc));
            acc = gfAdd(acc, term);
        }
    }
    return acc;
}

int main(void) {
    galField gf16;
    /* GF(16) with P(x) = x^4 + x + 1 (0x13) */
    assert(initTab(&gf16, 4u, 0x13u) == 0);

    const size_t n = 4u;
    uint8_t utri_buf[(n * (n + 1u)) / 2u];
    uint8_t dense_buf[n * n];
    uint8_t x_buf[n];

    galFieldUtri q = { .n = n, .elem = utri_buf };
    galFieldMat  Q = { .row = n, .col = n, .jump = n, .elem = dense_buf };
    galFieldVec  x = { .len = n, .elem = x_buf };

    /* Zero both buffers */
    for (size_t i = 0; i < (n * (n + 1u)) / 2u; i++) utri_buf[i] = 0u;
    for (size_t i = 0; i < n * n; i++) dense_buf[i] = 0u;

    /* Populate an upper-triangular quadratic form (folded into upper entries) */
    uint8_t vals[4][4] = {
        { 0x3, 0x5, 0x0, 0x9 },
        { 0x0, 0x7, 0x2, 0x0 },
        { 0x0, 0x0, 0x1, 0xb },
        { 0x0, 0x0, 0x0, 0x6 }
    };

    for (size_t r = 0; r < n; r++) {
        for (size_t c = r; c < n; c++) {
            utriSet(&q, r, c, vals[r][c]);
            dense_buf[r * n + c] = vals[r][c];
        }
    }

    /* Spot-check utriOff symmetry and exact offsets from the n=4 derivation */
    assert(utriOff(n, 0, 0) == 0u);
    assert(utriOff(n, 1, 1) == 4u);
    assert(utriOff(n, 2, 3) == 8u);
    assert(utriOff(n, 3, 2) == utriOff(n, 2, 3));
    assert(utriGet(&q, 3, 2) == utriGet(&q, 2, 3));

    /* Exhaustive check over all 16^4 = 65536 input vectors in GF(16) */
    for (uint32_t mask = 0u; mask < (1u << 16); mask++) {
        x_buf[0] = (uint8_t)((mask >> 0)  & 0x0fu);
        x_buf[1] = (uint8_t)((mask >> 4)  & 0x0fu);
        x_buf[2] = (uint8_t)((mask >> 8)  & 0x0fu);
        x_buf[3] = (uint8_t)((mask >> 12) & 0x0fu);

        uint8_t fast = utriEval(&gf16, &q, &x);
        uint8_t slow = denseQuadEval(&gf16, &Q, &x);
        assert(fast == slow);
    }

    printf("PASS: utriOff, utriGet/Set, and utriEval match dense across all 65536 GF(16) vectors.\n");
    return 0;
}
