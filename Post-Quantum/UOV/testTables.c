#include <stdint.h>
#include <stdio.h>
#include "tables.h"


static int test_field(uint8_t m, uint32_t poly, const char *name) {
    galField g;
    if (initTab(&g, m, poly) != 0) {
        fprintf(stderr, "[FAIL] %s: initTab failed (poly=0x%x)\n", name, poly);
        return 1;
    }

    uint32_t q = g.ord;
    uint32_t n = q - 1u;

    /* 1. Zero-element guards */
    if (g.inv[0] != 0u) {
        fprintf(stderr, "[FAIL] %s: inv[0] = %u (expected 0)\n", name, g.inv[0]);
        return 1;
    }

    /* 2. Exhaustive inverse & exponentiation checks */
    for (uint32_t a = 1u; a < q; a++) {
        uint8_t inv_tbl = g.inv[a];
        uint8_t inv_log = g.expTable[n - g.logTable[a]];

        if (inv_tbl != inv_log) {
            fprintf(stderr, "[FAIL] %s: inv mismatch at a=%u (pow=%u, log=%u)\n",
                    name, a, inv_tbl, inv_log);
            return 1;
        }
        if (gfTabMul(&g, (uint8_t)a, inv_tbl) != 1u) {
            fprintf(stderr, "[FAIL] %s: a * inv[a] != 1 at a=%u\n", name, a);
            return 1;
        }
        if (g.inv[inv_tbl] != (uint8_t)a) {
            fprintf(stderr, "[FAIL] %s: inv(inv(a)) != a at a=%u\n", name, a);
            return 1;
        }
    }

    /* 3. Exhaustive q^2 pair checks: add/sub, table vs clmul, commutativity */
    for (uint32_t a = 0u; a < q; a++) {
        for (uint32_t b = 0u; b < q; b++) {
            uint8_t ua = (uint8_t)a;
            uint8_t ub = (uint8_t)b;

            if (gfAdd(ua, ub) != gfSubs(ua, ub) || gfAdd(ua, ua) != 0u) {
                fprintf(stderr, "[FAIL] %s: add/sub failed at (%u, %u)\n", name, a, b);
                return 1;
            }

            uint8_t p_tab = gfTabMul(&g, ua, ub);
            uint8_t p_ref = mul(ua, ub, m, poly);
            uint8_t p_com = gfTabMul(&g, ub, ua);

            if (p_tab != p_ref) {
                fprintf(stderr, "[FAIL] %s: mul mismatch at (%u, %u): tab=%u ref=%u\n",
                        name, a, b, p_tab, p_ref);
                return 1;
            }
            if (p_tab != p_com) {
                fprintf(stderr, "[FAIL] %s: non-commutative at (%u, %u)\n", name, a, b);
                return 1;
            }
        }
    }

    printf("[PASS] %s (poly=0x%x, gen=%u, pairs=%u)\n", name, poly, g.gen, q * q);
    return 0;
}

int main(void) {
    int fails = 0;
    fails += test_field(4u, 0x13u,  "GF(16)");
    fails += test_field(8u, 0x11du, "GF(256)");
    return fails ? 1 : 0;
}
