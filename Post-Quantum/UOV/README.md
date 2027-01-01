# Unbalanced Oil and Vinegar (UOV)
[![UOV C CI](https://github.com/DocZeros/Cryptography/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/DocZeros/Cryptography/actions/workflows/ci.yml)    
A C implementation of the **Unbalanced Oil and Vinegar (UOV)** multivariate public-key signature scheme.

## NOTE
I am working on this project to understand Post-Quantum schemes in cryptography, and to gain knowledge on the deeper mathematics that goes into cryptography.   
THIS IS ONLY AN EDUCATIONAL IMPLEMENTATION AND NOT A CRYPTOGRAPHICALLY-SECURE, READY TO USE IMPLEMENTATION.

## Implementation
This project was mainly built to understand and implement the main features of UOV, including:
- Finite-field arithmetic
- Matrix and polynomial operations
- Key generation
- Signature generation
- Signature verification

## How It Works
1. **Key Generation:** Generate the private quadratic map and derive the corresponding public key.
2. **Signing:** Choose vinegar variables, solve for oil variables, and generate the signature.
3. **Verification:** Evaluate the public polynomials to verify the signature.

## Testing the files at different stages
tables.c - compile, then run the `.exe` file
```bash
gcc -O2 -Wall -Wextra testTables.c -o testTables.exe
.\testTables.exe
```
vecMat.c - generate `.o` files for both tables.c and vecMat.c, then compile the testvecMat.c into `.exe`, then run the executable
```bash
gcc -O2 -Wall -Wextra -c tables.c -o tables.o
gcc -O2 -Wall -Wextra -c vecMat.c -o vecMat.o
gcc -O2 -Wall -Wextra tables.o vecMat.o testvecMat.c -o testvecMat.exe
.\testvecMat.exe
```
for the gauss-jordan solver - generate the `.o` files for tables.c and vecMat.c, then compile testGauss.c into `.exe`, then run
```bash
gcc -O2 -Wall -Wextra -c tables.c -o tables.o
gcc -O2 -Wall -Wextra -c vecMat.c -o vecMat.o
gcc -O2 -Wall -Wextra tables.o vecMat.o testGauss.c -o testGauss.exe
.\testGauss.exe
```
