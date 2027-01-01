#include <stdio.h>
#include <stdlib.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>
#include "tables.h"

#define MAXORDER 256u
#define EXPTABLE 512u

//GARFIELD!!

uint8_t gfSubs(uint8_t a, uint8_t b){
    return a ^ b;
}

uint8_t gfAdd(uint8_t a, uint8_t b){
    return a ^ b;
    //remember that in a field with characteristic 2, -1 = 1
}

uint32_t polyReduc(uint32_t acc, uint8_t m, uint32_t poly){
    // this function should reduce the deg of the polynomial 
    // i.e. we DO NOT need any 1s beyond the mth bit
    int deg = 31;
    int top;

    for (int bit = 31; bit >= 0; bit--){
        if ((acc >> bit) & 1u){
            top = bit;
        }
        else{
            top = -1;
        }
    }

    while (deg >= 0 && ((acc >> deg) & 1u) == 0u){
        deg--;
    }

    while (deg >= (int)m){
        int shf = deg - (int)m;
        acc ^= (poly << shf);

        while (deg >= 0 && ((acc >> deg) & 1u) == 0u){
        deg--;
        }
    }
    return acc;
}


uint8_t mul(uint8_t a, uint8_t b, uint8_t m, uint32_t poly){
    // this fn just multiplies two polynomials
    // for example, 0101 translates to x^2 + 1 (think of bin but swap 2 with x)

    uint32_t acc = 0u;
    uint32_t conv = (uint32_t)a; 

    for (int i = 0; i < m; i++){
        if ((b >> i) & 1u){
            acc ^= (a << i);
        }
    }
    //bit specific operation vuln to timing channel, just a note

    return polyReduc(acc, m, poly);
}


// uses something called fermat inversion, research and note this down.
// seems useful...
uint8_t powMul (uint8_t a, uint32_t exp, uint8_t m, uint32_t poly){
    uint8_t r = 1u;
    uint8_t base = a;
    while (exp > 0u){
        if (exp & 1u) {
            r = mul(r, base, m, poly);
        }
        base = mul(base, base, m, poly);
        exp = exp >> 1u;
        // again, maybe vuln to timing channel because this is just sq and multiply :)
    }
    return r;
}

//initing the tables now
int initTab(galField *g, uint8_t m, uint32_t poly){
    uint32_t q = 1u << m;
    uint32_t n = q - 1u;


    memset(g, 0, sizeof(*g));
    g->ord = (uint16_t) q;
    g->m = m;
    g->poly = poly;

    for (int i = 2; i < q; i++){
        uint8_t curr = 1u;
        uint32_t j = 0u;

        for (; j < n; j++){
            //populate table anyway
            g->expTable[j] = curr;
            g->logTable[curr] = (uint16_t)j;

            curr = mul(curr, (uint8_t)i, m, poly);

            //terminate early if we found a number that returns back to starting point way quicker
            if (curr == 1u && j + 1u < n){
                break;
            }
        }

        //log a belongs to [0, n-1], copying those values for log b so that we essentially wrap back
        if (j == n && curr == 1u){
            g->gen = (uint8_t)i;
            memcpy(&g->expTable[n], g->expTable, n); 
            break;
        }
    }
    if (g->gen == 0u){
        return -1;
    }

    //for inv table
    g->inv[0] = 0u;
    for (uint32_t a = 1u; a < q; a++){
        g->inv[a] = powMul((uint8_t)a, q-2u, m, poly);
    }
    return 0;
}

uint8_t gfTabMul(galField *g, uint8_t a, uint8_t b){
    if (a == 0u || b == 0u){
        return 0u;
    }
    return g->expTable[g->logTable[a] + g->logTable[b]];
}
