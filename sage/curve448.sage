# curve448 / edwards448 ("Goldilocks"), RFC 7748 and RFC 8032.
#
# Derives the constants of src/curve/curve448.rs and the known answers of its
# tests, and checks the relations they have to satisfy:
#
# * the edwards448 curve x^2 + y^2 = 1 + d*x^2*y^2 (d = -39081) is complete
#   (d is not a square), has order 4*q, and the RFC 8032 base point has order q
# * the RFC 7748 4-isogeny edwards448 -> curve448 is a group homomorphism, sends
#   the edwards448 base point to the curve448 one (u = 5), and composed with
#   the RFC 7748 map back to edwards448 is the multiplication by 4
#
# Run with: sage sage/curve448.sage

import hashlib

p = 2**448 - 2**224 - 1
F = GF(p)
q = 2**446 - 13818066809895115352007386748515426880336692474882178609894547503885
assert is_prime(p) and is_prime(q)
assert p % 4 == 3

# ---------------------------------------------------------------------------
# edwards448: x^2 + y^2 = 1 + d x^2 y^2
# ---------------------------------------------------------------------------

d = F(-39081)
assert not d.is_square(), "d must be a non-square for the addition law to be complete"

GX = F(224580040295924300187604334099896036246789641632564134246125461686950415467406032909029192869357953282578032075146446173674602635247710)
GY = F(298819210078481492676017930443930673437544040154080242095928241372331506189835876003536878655418784733982303233503462500531545062832660)
G = (GX, GY)
O = (F(0), F(1))

def on_curve(P):
    x, y = P
    return x**2 + y**2 == 1 + d * x**2 * y**2

def ed_add(P, Q):
    (x1, y1), (x2, y2) = P, Q
    t = d * x1 * x2 * y1 * y2
    return ((x1 * y2 + y1 * x2) / (1 + t), (y1 * y2 - x1 * x2) / (1 - t))

def ed_mul(k, P):
    R = O
    for bit in Integer(k).bits()[::-1]:
        R = ed_add(R, R)
        if bit:
            R = ed_add(R, P)
    return R

assert on_curve(G)
assert ed_mul(q, G) == O

# the 4-torsion: (0, -1) has order 2, (+-1, 0) order 4
T2 = (F(0), F(-1))
T4 = (F(1), F(0))
assert on_curve(T2) and on_curve(T4)
assert ed_add(T4, T4) == T2 and ed_add(T2, T2) == O

# the curve order is 4*q: through the birational equivalence with the
# Weierstrass form of the Montgomery curve the 4-isogeny targets, which is
# isogenous, hence of the same order
E = EllipticCurve(F, [0, 156326, 0, 1, 0])
assert E.order() == 4 * q

# ---------------------------------------------------------------------------
# RFC 7748 4-isogeny and its dual
# ---------------------------------------------------------------------------

def to_mont(P):
    x, y = P
    return (y**2 / x**2, (2 - x**2 - y**2) * y / x**3)

def from_mont(Q):
    u, v = Q
    x = 4 * v * (u**2 - 1) / (u**4 - 2 * u**2 + 4 * v**2 + 1)
    y = -(u**5 - 2 * u**3 - 4 * u * v**2 + u) / (u**5 - 2 * u**2 * v**2 - 2 * u**3 - 2 * v**2 + u)
    return (x, y)

MG = to_mont(G)
assert E(MG[0], MG[1]) is not None
assert MG[0] == 5, "the 4-isogeny sends the edwards448 base point to u = 5"
for k in [2, 3, 1000]:
    P = ed_mul(k, G)
    assert E(to_mont(P)) == k * E(MG)
    assert from_mont(to_mont(P)) == ed_mul(4 * k, G)

# ---------------------------------------------------------------------------
# constants
# ---------------------------------------------------------------------------

def be(v, n=56):
    return int(v).to_bytes(n, 'big')

def rust(b, indent="    "):
    out = []
    for i in range(0, len(b), 16):
        out.append(indent + " ".join("0x%02x," % c for c in b[i:i+16]))
    return "\n".join(out)

def const(name, v):
    print("const %s: [u8; 56] = [\n%s\n];" % (name, rust(be(v))))

print("// big-endian constants")
const("ED_D_BYTES", d)
const("ED_D2_BYTES", 2 * d)
const("ED_GX_BYTES", GX)
const("ED_GY_BYTES", GY)
const("ED_GT_BYTES", GX * GY)
const("PM3D4_BYTES", (p - 3) // 4)
print()

# ---------------------------------------------------------------------------
# known answers: affine k*G, little-endian
# ---------------------------------------------------------------------------

def rust_le(b, indent="            "):
    out = []
    for i in range(0, len(b), 14):
        out.append(indent + ",".join("0x%02x" % c for c in b[i:i+14]) + ",")
    return "\n".join(out)

kat_ks = [2, 3, 5, 100, 1000, 0x0123456789abcdef, q - 1,
          int.from_bytes(bytes((i * 7 + 3) & 0xff for i in range(56)), 'little') % q]
print("// (k, x, y) little-endian")
for k in kat_ks:
    x, y = ed_mul(k, G)
    print("    (")
    print("        // k = %s" % hex(k))
    for v in [k, x, y]:
        print("        [\n%s\n        ]," % rust_le(int(v).to_bytes(56, 'little')))
    print("    ),")
print()

# ---------------------------------------------------------------------------
# RFC 8032 section 7.4: the secret scalar and public key of the first vectors
# ---------------------------------------------------------------------------

def encode(P):
    x, y = P
    b = bytearray(int(y).to_bytes(57, 'little'))
    b[56] |= (int(x) & 1) << 7
    return bytes(b)

def secret_scalar(seed):
    h = bytearray(hashlib.shake_256(seed).digest(114)[:57])
    h[0] &= 0xfc
    h[55] |= 0x80
    h[56] = 0
    return int.from_bytes(h, 'little')

rfc_vectors = [
    ("6c82a562cb808d10d632be89c8513ebf6c929f34ddfa8c9f63c9960ef6e348a3"
     "528c8a3fcc2f044e39a3fc5b94492f8f032e7549a20098f95b",
     "5fd7449b59b461fd2ce787ec616ad46a1da1342485a70e1f8a0ea75d80e96778"
     "edf124769b46c7061bd6783df1e50f6cd1fa1abeafe8256180"),
    ("c4eab05d357007c632f3dbb48489924d552b08fe0c353a0d4a1f00acda2c463a"
     "fbea67c5e8d2877c5e3bc397a659949ef8021e954e0a12274e",
     "43ba28f430cdff456ae531545f7ecd0ac834a55d9358c0372bfa0c6c6798c086"
     "6aea01eb00742802b8438ea4cb82169c235160627b4c3a9480"),
]
print("// RFC 8032 7.4: (secret scalar s, little-endian, public key)")
for seed_hex, pub_hex in rfc_vectors:
    s = secret_scalar(bytes.fromhex(seed_hex))
    A = encode(ed_mul(s, G))
    assert A.hex() == pub_hex, "public key mismatch for seed %s" % seed_hex
    print("s = %s\nA = %s" % (int(s).to_bytes(57, 'little').hex(), A.hex()))
