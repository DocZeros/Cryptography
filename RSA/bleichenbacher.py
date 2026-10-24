from base import powMod, primeGen, f
import random

m = random.randint(0, 1099)
e = 65537
d, n = f(m, e)
k = (n.bit_length() + 7) // 8

print(f'Message: {m}')

def pad(m, k):
    m = m.to_bytes(10, byteorder='big')
    padLength = (k - len(m)) - 3
    pkcs = bytes(random.randint(1, 255) for _ in range(padLength))
    em = b"\x00\x02" + pkcs + b"\x00" + m
    return em

enc = pad(m, k)
m = int.from_bytes(enc, byteorder='big')
c = powMod(m, e, n)


def oracle(c, d, n, k):
    plain = powMod(c, d, n)
    encoded = plain.to_bytes(k)
    if len(encoded) != k or encoded[0] != 0x00 or encoded[1] != 0x02:
        return False

    try:
        sep = encoded.index(0x00, 2)
    except ValueError:
        return False

    if sep < 10:
        return False
    
    return True

print(f'Oracle says: {oracle(c, d, n, k)}')



#                          x x x --------------------------- ATTACK STARTS FROM HERE --------------------------- x x x
B = 256 ** (k-2)
prev = [(2*B, 3*B - 1)]
s = 2

while True:
    mutated = (c * powMod(s, e, n)) % n
    if oracle(mutated, d, n, k):
        break
    s += 1

def interUp(prev, s, n, B):
    curr = []

    for a, b in prev:
        rMin = -(-(a*s - (3*B - 1)) // n)
        rMax = (b*s - 2*B) // n

        for r in range(max(0, rMin), rMax + 1):
            l = max(a, -(-(2*B + r*n)//s))
            u = min(b, ((3*B - 1) + r*n)//s)
            if l <= u:
                curr.append((l, u))
    return curr

prev = interUp(prev, s, n, B)

def ceilDiv(a, b):
    return -(-a // b)

def nextS(c, e, n, B, d, k, prev, s):
    if len(prev) > 1:
        while True:
            s += 1
            mut = (c * powMod(s, e, n)) % n
            if oracle(mut, d, n, k):
                return s
            

    a, b = prev[0]
    r = ceilDiv(2*(b*s - 2*B), n)
    while True:
        mini = ceilDiv(2*B + r*n, b)
        maxi = (3*B - 1 + r*n) // a

        for candidate in range(mini, maxi + 1):
            mutated = (c * powMod(candidate, e, n)) % n
            if oracle(mutated, d, n, k):
                return candidate
        r += 1

while not (len(prev) == 1 and prev[0][0] == prev[0][1]):
    s = nextS(c, e, n, B, d, k, prev, s)
    prev = interUp(prev, s, n, B)

    if not prev:
        raise RuntimeError("Check oracle and bounds")



foundEnc = int(prev[0][0])
fBytes = foundEnc.to_bytes(k, byteorder='big')
sepIdx = fBytes.index(b'\x00', 2)
fMsgBytes = fBytes[sepIdx + 1:]
fMsg = int.from_bytes(fMsgBytes)
print(f'Found ENCODED integer: {foundEnc}')
print(f'Found bytes: {fBytes}')
print(f'Recovered encoding: {fBytes == enc}')
print(f'Found message using attack: {fMsg}')