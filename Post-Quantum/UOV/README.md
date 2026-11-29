# Unbalanced Oil and Vinegar (UOV)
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

## Building
Requires GCC or another C compiler.

```bash
gcc -o uov <source_files>.c
./uov
```
