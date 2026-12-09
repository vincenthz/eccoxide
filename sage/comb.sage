# Generate fixed-base (generator) precomputation tables for the SEC2 curves.
#
# Run with:   sage sage/comb.sage
#
# Writes one binary table per curve to src/params/comb/<curve>.bin, each
# embedded in the library via include_bytes!. `comb_gen.py` is a dependency-free
# python equivalent that produces byte-for-byte identical files; both are
# validated by the Rust test-suite (`mul_base(k) == G * k` for every curve).
#
# Layout (per-position 4-bit window):
#
#     For each window position i in 0..windows and digit j in 1..=15:
#         table[i][j] = (j * 16^i) * G        (affine x, y)
#
#     windows = ceil(scalar_bits / 8) * 2     (two nibbles per scalar byte)
#
# The j=0 entry (point at infinity) is implicit and not stored. Each entry is
# `x || y`, big-endian over ceil(field_bits / 8) bytes; windows low-weight
# first, digits 1..15 in order. `a` is 0 for the Koblitz (k1) curves and
# BLS12-381 G1, and p-3 for the NIST (r1) curves.
#
# edwards25519 departs from this: its comb reads signed digits, so a window
# holds only the magnitudes 1..=8, each in the "niels" form of the a = -1
# addition formula. See `gen_edwards25519`. edwards448 reads signed digits
# too, its entries in the cached form of the a = 1 addition formula. See
# `gen_edwards448`.

import os

# (name, p, field_bits, scalar_bits, b, gx, gy)
curves = [
    ("p112r1", 0xdb7c2abf62e35e668076bead208b, 112, 112,
     0x659ef8ba043916eede8911702b22,
     0x9487239995a5ee76b55f9c2f098,
     0xa89ce5af8724c0a23e0e0ff77500),
    ("p128r1", 0xfffffffdffffffffffffffffffffffff, 128, 128,
     0xe87579c11079f43dd824993c2cee5ed3,
     0x161ff7528b899b2d0c28607ca52c5b86,
     0xcf5ac8395bafeb13c02da292dded7a83),
    ("p160k1", 0xfffffffffffffffffffffffffffffffeffffac73, 160, 161,
     0x7,
     0x3b4c382ce37aa192a4019e763036f4f5dd4d7ebb,
     0x938cf935318fdced6bc28286531733c3f03c4fee),
    ("p160r1", 0xffffffffffffffffffffffffffffffff7fffffff, 160, 161,
     0x1c97befc54bd7a8b65acf89f81d4d4adc565fa45,
     0x4a96b5688ef573284664698968c38bb913cbfc82,
     0x23a628553168947d59dcc912042351377ac5fb32),
    ("p160r2", 0xfffffffffffffffffffffffffffffffeffffac73, 160, 161,
     0xb4e134d3fb59eb8bab57274904664d5af50388ba,
     0x52dcb034293a117e1f4ff11b30f7199d3144ce6d,
     0xfeaffef2e331f296e071fa0df9982cfea7d43f2e),
    ("p192k1", 2^192 - 2^32 - 2^12 - 2^8 - 2^7 - 2^6 - 2^3 - 1, 192, 192,
     3,
     0xDB4FF10EC057E9AE26B07D0280B7F4341DA5D1B1EAE06C7D,
     0x9B2F2F6D9C5628A7844163D015BE86344082AA88D95E2F9D),
    ("p192r1", 2^192 - 2^64 - 1, 192, 192,
     0x64210519E59C80E70FA7E9AB72243049FEB8DEECC146B9B1,
     0x188DA80EB03090F67CBF20EB43A18800F4FF0AFD82FF1012,
     0x07192B95FFC8DA78631011ED6B24CDD573F977A11E794811),
    ("p224k1", 2^224 - 2^32 - 2^12 - 2^11 - 2^9 - 2^7 - 2^4 - 2 - 1, 224, 225,
     5,
     0xA1455B334DF099DF30FC28A169A467E9E47075A90F7E650EB6B7A45C,
     0x7E089FED7FBA344282CAFBD6F7E319F7C0B0BD59E2CA4BDB556D61A5),
    ("p224r1", 2^224 - 2^96 + 1, 224, 224,
     0xB4050A850C04B3ABF54132565044B0B7D7BFD8BA270B39432355FFB4,
     0xB70E0CBD6BB4BF7F321390B94A03C1D356C21122343280D6115C1D21,
     0xBD376388B5F723FB4C22DFE6CD4375A05A07476444D5819985007E34),
    ("p256k1", 2^256 - 2^32 - 2^9 - 2^8 - 2^7 - 2^6 - 2^4 - 1, 256, 256,
     7,
     0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798,
     0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8),
    ("p256r1", 2^256 - 2^224 + 2^192 + 2^96 - 1, 256, 256,
     0x5AC635D8AA3A93E7B3EBBD55769886BC651D06B0CC53B0F63BCE3C3E27D2604B,
     0x6B17D1F2E12C4247F8BCE6E563A440F277037D812DEB33A0F4A13945D898C296,
     0x4FE342E2FE1A7F9B8EE7EB4A7C0F9E162BCE33576B315ECECBB6406837BF51F5),
    ("p384r1", 2^384 - 2^128 - 2^96 + 2^32 - 1, 384, 384,
     0xB3312FA7E23EE7E4988E056BE3F82D19181D9C6EFE8141120314088F5013875AC656398D8A2ED19D2A85C8EDD3EC2AEF,
     0xAA87CA22BE8B05378EB1C71EF320AD746E1D3B628BA79B9859F741E082542A385502F25DBF55296C3A545E3872760AB7,
     0x3617DE4A96262C6F5D9E98BF9292DC29F8F41DBD289A147CE9DA3113B5F0B8C00A60B1CE1D7E819D7A431D7C90EA0E5F),
    ("p521r1", 2^521 - 1, 521, 521,
     0x0051953EB9618E1C9A1F929A21A0B68540EEA2DA725B99B315F3B8B489918EF109E156193951EC7E937B1652C0BD3BB1BF073573DF883D2C34F1EF451FD46B503F00,
     0x00C6858E06B70404E9CD9E3ECB662395B4429C648139053FB521F828AF606B4D3DBAA14B5E77EFE75928FE1DC127A2FFA8DE3348B3C1856A429BF97E7E31C2E5BD66,
     0x011839296A789A3BC0045C8A5FB42C7D1BD998F54449579B446817AFBD17273E662C97EE72995EF42640C550B9013FAD0761353C7086A272C24088BE94769FD16650),
    # SM2 (GB/T 32918 / GM/T 0003): a = p-3, like the r1 curves.
    ("sm2", 2^256 - 2^224 - 2^96 + 2^64 - 1, 256, 256,
     0x28E9FA9E9D9F5E344D5A9E4BCF6509A7F39789F515AB8F92DDBCBD414D940E93,
     0x32C4AE2C1F1981195F9904466A39C9948FE30BBFF2660BE1715A4589334C74C7,
     0xBC3736A2F4F6779C59BDCEE36B692153D0A9877CC62A474002DF32E52139F0A0),
    # BLS12-381 G1: y^2 = x^3 + 4 over the 381-bit base field, prime-order
    # subgroup of 255-bit order r (so 64 four-bit windows, like the 256-bit
    # scalar curves).
    ("bls12_381",
     0x1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffaaab, 381, 255,
     4,
     0x17f1d3a73197d7942695638c4fa9ac0fc3688c4f9774b905a14e3a3f171bac586c55e83ff97a1aeffb3af00adb22c6bb,
     0x08b3f481e3aaa0f1a09e30ed741d8ae4fcf5e095d5d00af600db18cb2c04b3edd03cc744a2888ae40caa232946c5e7e1),
]

def gen_curve(name, p, field_bits, scalar_bits, b, gx, gy, out_dir):
    # a = 0 for the Koblitz (k1) curves and BLS12-381, p-3 for the NIST (r1) curves
    a = 0 if (name.endswith("k1") or name.startswith("bls")) else (p - 3) % p
    field_bytes = (field_bits + 7) // 8
    windows = ((scalar_bits + 7) // 8) * 2

    F = GF(p)
    E = EllipticCurve(F, [F(a), F(b)])
    G = E(gx, gy)

    def coord(n):
        return "[" + ",".join("0x%02x" % b for b in int(n).to_bytes(field_bytes, "big")) + "]"

    lines = []
    lines.append("// @generated by sage/comb.sage -- do not edit.")
    lines.append("//")
    lines.append("// Fixed-base (generator) precomputation table for %s." % name)
    lines.append("// Per-position 4-bit window: COMB_TABLE[i][j] = (j + 1) * 16^i * G as the")
    lines.append("// affine coordinates (x, y), each big-endian over %d bytes. Window i carries" % field_bytes)
    lines.append("// weight 16^i (low-weight first); j in 0..15 covers the digits 1..=15.")
    lines.append("pub const COMB_WINDOWS: usize = %d;" % windows)
    lines.append("pub static COMB_TABLE: [[([u8; %d], [u8; %d]); 15]; COMB_WINDOWS] = [" % (field_bytes, field_bytes))
    base = G  # 16^0 * G
    for _ in range(windows):
        lines.append("    [")
        acc = base  # j = 1
        for j in range(1, 16):
            if j > 1:
                acc = acc + base
            x, y = acc.xy()
            lines.append("        (%s, %s)," % (coord(x), coord(y)))
        lines.append("    ],")
        base = 16 * base
    lines.append("];")

    path = os.path.join(out_dir, "%s.rs" % name)
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    print("%-8s field=%2dB windows=%3d -> %s" % (name, field_bytes, windows, path))

def gen_edwards25519(out_dir):
    # curve25519 uses the birationally-equivalent twisted Edwards curve
    # edwards25519: -x^2 + y^2 = 1 + d*x^2*y^2 over Fp, p = 2^255 - 19.
    #
    # Sage's EllipticCurve only models the short-Weierstrass form, so the
    # multiples are computed here with the (complete, a = -1) affine Edwards
    # addition. Only `**`/`//`/`pow` are used so this also runs under plain
    # python3. Scalars are 32 bytes -> 64 four-bit windows.
    p = 2**255 - 19
    d = (-121665 * pow(121666, p - 2, p)) % p
    gx = 15112221349535400772501151409588531511454012693041857206046113283949847762202
    gy = 46316835694926478169428394003475163141307993866256225615783033603165251855960
    windows = 64

    def inv(a):
        return pow(a, p - 2, p)

    def ed_add(P, Q):
        x1, y1 = P
        x2, y2 = Q
        xx = (x1 * x2) % p
        yy = (y1 * y2) % p
        dxy = (d * xx % p) * yy % p
        x3 = (x1 * y2 + y1 * x2) % p * inv((1 + dxy) % p) % p
        y3 = (yy + xx) % p * inv((1 - dxy) % p) % p  # -a = 1
        return (x3, y3)

    # curve25519's native byte order is little-endian, so the embedded
    # coordinates are stored little-endian (decoded with from_bytes_unchecked_le).
    def coord(n):
        return "[" + ",".join("0x%02x" % b for b in int(n % p).to_bytes(32, "little")) + "]"

    # The comb reads *signed* 4-bit digits, so a window only has to hold the
    # magnitudes 1..=8: the negative digits reuse the same entry, negated (which
    # on the stored form is a swap of the first two values and an opposite of
    # the third). Entries are in the "niels" form the complete a = -1 addition
    # reads from its right-hand operand, with z = 1 left out.
    comb_digits = 8

    lines = []
    lines.append("// @generated by sage/comb.sage -- do not edit.")
    lines.append("//")
    lines.append("// Fixed-base (generator) precomputation tables for curve25519 (edwards25519).")
    lines.append("// Per-position signed 4-bit window: COMB_TABLE[i][j] = (j + 1) * 16^i * G as")
    lines.append("// the three values `(y - x, y + x, 2*d*x*y)` that the complete `a = -1`")
    lines.append("// addition formula reads from its right-hand operand, each little-endian over")
    lines.append("// 32 bytes. `z` is 1 for every entry and is therefore not stored.")
    lines.append("// Window i carries weight 16^i (low-weight first); j in 0..%d covers the digit" % comb_digits)
    lines.append("// magnitudes 1..=%d, a negative digit reusing the entry of its magnitude." % comb_digits)
    lines.append("pub const COMB_WINDOWS: usize = %d;" % windows)
    lines.append("pub const COMB_DIGITS: usize = %d;" % comb_digits)
    lines.append("pub static COMB_TABLE: [[([u8; 32], [u8; 32], [u8; 32]); COMB_DIGITS]; COMB_WINDOWS] = [")
    base = (gx, gy)  # 16^0 * G
    for _ in range(windows):
        lines.append("    [")
        acc = base  # j = 1
        for j in range(1, comb_digits + 1):
            if j > 1:
                acc = ed_add(acc, base)
            x, y = acc
            t2d = (2 * d % p) * (x * y % p) % p
            lines.append("        (%s, %s, %s)," % (coord(y - x), coord(y + x), coord(t2d)))
        lines.append("    ],")
        for _ in range(4):  # base *= 16
            base = ed_add(base, base)
    lines.append("];")

    # Second table, for the *variable-time* width-w wNAF double-scalar
    # multiplication of the Ed25519 verification: the odd multiples
    # 1*G, 3*G, ..., (2^(w-1) - 1)*G. Each entry is stored in the form the
    # complete a = -1 addition formula reads from its right-hand operand
    # (y - x, y + x, 2*d*x*y), which is also all it needs since z = 1 here.
    wnaf_w = 8
    wnaf_len = 1 << (wnaf_w - 2)

    lines.append("")
    lines.append("/// Width of the signed window (wNAF) the table below serves.")
    lines.append("pub const WNAF_BASE_W: u32 = %d;" % wnaf_w)
    lines.append("")
    lines.append("/// Odd multiples of the generator for the variable-time width-`WNAF_BASE_W`")
    lines.append("/// wNAF: `WNAF_BASE_TABLE[i]` is `(2*i + 1) * G`, as the three values")
    lines.append("/// `(y - x, y + x, 2*d*x*y)` that the complete `a = -1` addition formula reads")
    lines.append("/// from its right-hand operand, each little-endian over 32 bytes. `z` is 1 for")
    lines.append("/// every entry and is therefore not stored.")
    lines.append("pub const WNAF_BASE_TABLE: [([u8; 32], [u8; 32], [u8; 32]); 1 << (WNAF_BASE_W - 2)] = [")
    dbl = ed_add((gx, gy), (gx, gy))  # 2*G
    acc = (gx, gy)  # 1*G
    for i in range(wnaf_len):
        if i > 0:
            acc = ed_add(acc, dbl)
        x, y = acc
        t2d = (2 * d % p) * (x * y % p) % p
        lines.append("    (%s, %s, %s)," % (coord(y - x), coord(y + x), coord(t2d)))
    lines.append("];")

    path = os.path.join(out_dir, "curve25519.rs")
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    print("%-8s field=32B windows=%3d wnaf=%d(w=%d) -> %s"
          % ("25519", windows, wnaf_len, wnaf_w, path))


def gen_edwards448(out_dir):
    # edwards448 is the untwisted Edwards curve x^2 + y^2 = 1 + d*x^2*y^2
    # (a = 1, d = -39081) over Fp, p = 2^448 - 2^224 - 1, with the RFC 8032
    # base point. Uses the complete a = 1 affine Edwards addition; only
    # **/pow are used so this also runs under plain python3. Scalars are
    # reduced modulo q < 2^446, 56 bytes -> 112 four-bit windows.
    p = 2**448 - 2**224 - 1
    d = (-39081) % p
    gx = 224580040295924300187604334099896036246789641632564134246125461686950415467406032909029192869357953282578032075146446173674602635247710
    gy = 298819210078481492676017930443930673437544040154080242095928241372331506189835876003536878655418784733982303233503462500531545062832660
    windows = 112

    def inv(a):
        return pow(a, p - 2, p)

    def ed_add(P, Q):
        x1, y1 = P
        x2, y2 = Q
        xx = (x1 * x2) % p
        yy = (y1 * y2) % p
        dxy = (d * xx % p) * yy % p
        x3 = (x1 * y2 + y1 * x2) % p * inv((1 + dxy) % p) % p
        y3 = (yy - xx) % p * inv((1 - dxy) % p) % p  # a = 1
        return (x3, y3)

    # the curve448 field, like curve25519's, is natively little-endian: the
    # coordinates are decoded with from_bytes_unchecked_le
    def coord(n):
        return "[" + ",".join("0x%02x" % b for b in int(n % p).to_bytes(56, "little")) + "]"

    # Signed digits as for edwards25519, so a window holds the magnitudes
    # 1..=8 and a negative digit reuses its entry negated (an opposite of the
    # first and third values). With a = 1 the addition needs X1*x2 and Y1*y2
    # apart, so the entries are (x, y, d*x*y) rather than a niels form.
    comb_digits = 8

    lines = []
    lines.append("// @generated by sage/comb.sage -- do not edit.")
    lines.append("//")
    lines.append("// Fixed-base (generator) precomputation table for curve448 (edwards448).")
    lines.append("// Per-position signed 4-bit window: COMB_TABLE[i][j] = (j + 1) * 16^i * G as")
    lines.append("// the three values `(x, y, d*x*y)` that the complete `a = 1` addition formula")
    lines.append("// reads from its right-hand operand, each little-endian over 56 bytes. `z` is")
    lines.append("// 1 for every entry and is therefore not stored.")
    lines.append("// Window i carries weight 16^i (low-weight first); j in 0..%d covers the digit" % comb_digits)
    lines.append("// magnitudes 1..=%d, a negative digit reusing the entry of its magnitude." % comb_digits)
    lines.append("pub const COMB_WINDOWS: usize = %d;" % windows)
    lines.append("pub const COMB_DIGITS: usize = %d;" % comb_digits)
    lines.append("pub static COMB_TABLE: [[([u8; 56], [u8; 56], [u8; 56]); COMB_DIGITS]; COMB_WINDOWS] = [")
    base = (gx, gy)  # 16^0 * G
    for _ in range(windows):
        lines.append("    [")
        acc = base  # j = 1
        for j in range(1, comb_digits + 1):
            if j > 1:
                acc = ed_add(acc, base)
            x, y = acc
            lines.append("        (%s, %s, %s)," % (coord(x), coord(y), coord(d * x % p * y)))
        lines.append("    ],")
        for _ in range(4):  # base *= 16
            base = ed_add(base, base)
    lines.append("];")

    # Second table, for the *variable-time* width-w wNAF double-scalar
    # multiplication of the Ed448 verification: the odd multiples
    # 1*G, 3*G, ..., (2^(w-1) - 1)*G, in the same (x, y, d*x*y) form.
    wnaf_w = 8
    wnaf_len = 1 << (wnaf_w - 2)

    lines.append("")
    lines.append("/// Width of the signed window (wNAF) the table below serves.")
    lines.append("pub const WNAF_BASE_W: u32 = %d;" % wnaf_w)
    lines.append("")
    lines.append("/// Odd multiples of the generator for the variable-time width-`WNAF_BASE_W`")
    lines.append("/// wNAF: `WNAF_BASE_TABLE[i]` is `(2*i + 1) * G`, as the three values")
    lines.append("/// `(x, y, d*x*y)` that the complete `a = 1` addition formula reads from its")
    lines.append("/// right-hand operand, each little-endian over 56 bytes. `z` is 1 for every")
    lines.append("/// entry and is therefore not stored.")
    lines.append("pub const WNAF_BASE_TABLE: [([u8; 56], [u8; 56], [u8; 56]); 1 << (WNAF_BASE_W - 2)] = [")
    dbl = ed_add((gx, gy), (gx, gy))  # 2*G
    acc = (gx, gy)  # 1*G
    for i in range(wnaf_len):
        if i > 0:
            acc = ed_add(acc, dbl)
        x, y = acc
        lines.append("    (%s, %s, %s)," % (coord(x), coord(y), coord(d * x % p * y)))
    lines.append("];")

    path = os.path.join(out_dir, "curve448.rs")
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    print("%-8s field=56B windows=%3d wnaf=%d(w=%d) -> %s"
          % ("448", windows, wnaf_len, wnaf_w, path))


def gen_jubjub(out_dir):
    # Jubjub is the twisted Edwards curve -x^2 + y^2 = 1 + d*x^2*y^2 (a = -1)
    # over the BLS12-381 scalar field Fr. Its base field is big-endian (unlike
    # edwards25519), so coordinates are stored big-endian over 32 bytes and
    # decoded with from_bytes_unchecked_be. Uses the complete a = -1 affine
    # Edwards addition; only **/pow are used so this also runs under plain
    # python3. Scalars are 32 bytes -> 64 four-bit windows.
    p = 0x73eda753299d7d483339d80809a1d80553bda402fffe5bfeffffffff00000001
    d = (-10240 * pow(10241, p - 2, p)) % p
    gx = 0x5183972af8eff38ca624b4df00384882000c546bf2f39ede7f4ecf1a74f976c4
    gy = 0x3b43f8472ca2fc2c9e8fcc5abd9dc308096c8707ffa6833b146bad709349702e
    windows = 64

    def inv(a):
        return pow(a, p - 2, p)

    def ed_add(P, Q):
        x1, y1 = P
        x2, y2 = Q
        xx = (x1 * x2) % p
        yy = (y1 * y2) % p
        dxy = (d * xx % p) * yy % p
        x3 = (x1 * y2 + y1 * x2) % p * inv((1 + dxy) % p) % p
        y3 = (yy + xx) % p * inv((1 - dxy) % p) % p  # -a = 1
        return (x3, y3)

    def coord(n):
        return "[" + ",".join("0x%02x" % b for b in int(n % p).to_bytes(32, "big")) + "]"

    lines = []
    lines.append("// @generated by sage/comb.sage -- do not edit.")
    lines.append("//")
    lines.append("// Fixed-base (generator) precomputation table for Jubjub.")
    lines.append("// Per-position 4-bit window: COMB_TABLE[i][j] = (j + 1) * 16^i * G as the")
    lines.append("// affine twisted-Edwards coordinates (x, y), each big-endian over 32 bytes.")
    lines.append("// Window i carries weight 16^i (low-weight first); j in 0..15 covers digits 1..=15.")
    lines.append("pub const COMB_WINDOWS: usize = %d;" % windows)
    lines.append("pub static COMB_TABLE: [[([u8; 32], [u8; 32]); 15]; COMB_WINDOWS] = [")
    base = (gx, gy)  # 16^0 * G
    for _ in range(windows):
        lines.append("    [")
        acc = base  # j = 1
        for j in range(1, 16):
            if j > 1:
                acc = ed_add(acc, base)
            x, y = acc
            lines.append("        (%s, %s)," % (coord(x), coord(y)))
        lines.append("    ],")
        for _ in range(4):  # base *= 16
            base = ed_add(base, base)
    lines.append("];")

    path = os.path.join(out_dir, "jubjub.rs")
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    print("%-8s field=32B windows=%3d -> %s" % ("jubjub", windows, path))


def gen_bls12_381_g2(out_dir):
    # BLS12-381 G2 is defined over the quadratic extension Fp2 = Fp[u]/(u^2 + 1),
    # so its coordinates are pairs (c0, c1). The short-Weierstrass twist is
    # y^2 = x^3 + 4(1 + u). Only +/-/*/pow are used, so this also runs under
    # plain python3. Scalars are 32 bytes -> 64 four-bit windows, and each
    # coordinate is stored `c1 || c0`, big-endian over 48 bytes each.
    p = 0x1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffaaab
    b = (4, 4)
    gx = (0x024aa2b2f08f0a91260805272dc51051c6e47ad4fa403b02b4510b647ae3d1770bac0326a805bbefd48056c8c121bdb8,
          0x13e02b6052719f607dacd3a088274f65596bd0d09920b61ab5da61bbdc7f5049334cf11213945d57e5ac7d055d042b7e)
    gy = (0x0ce5d527727d6e118cc9cdc6da2e351aadfd9baa8cbdd3a76d429a695160d12c923ac9cc3baca289e193548608b82801,
          0x0606c4a02ea734cc32acd2b02bc28b99cb3e287e85a763af267492ab572e99ab3f370d275cec1da1aaa9075ff05f79be)
    field_bytes = 48
    windows = 64

    def inv(a):
        return pow(a, p - 2, p)

    def f2_mul(x, y):
        return ((x[0] * y[0] - x[1] * y[1]) % p, (x[0] * y[1] + x[1] * y[0]) % p)

    def f2_sub(x, y):
        return ((x[0] - y[0]) % p, (x[1] - y[1]) % p)

    def f2_add(x, y):
        return ((x[0] + y[0]) % p, (x[1] + y[1]) % p)

    def f2_inv(x):
        t = inv((x[0] * x[0] + x[1] * x[1]) % p)
        return ((x[0] * t) % p, ((-x[1]) * t) % p)

    def ec_add(P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if f2_add(y1, y2) == (0, 0):
                return None
            l = f2_mul(f2_mul((3, 0), f2_mul(x1, x1)), f2_inv(f2_add(y1, y1)))
        else:
            l = f2_mul(f2_sub(y2, y1), f2_inv(f2_sub(x2, x1)))
        x3 = f2_sub(f2_sub(f2_mul(l, l), x1), x2)
        y3 = f2_sub(f2_mul(l, f2_sub(x1, x3)), y1)
        return (x3, y3)

    def coord(e):
        # the imaginary component leads, as `Fp2::to_bytes` does
        raw = int(e[1]).to_bytes(field_bytes, "big") + int(e[0]).to_bytes(field_bytes, "big")
        return "[" + ",".join("0x%02x" % b for b in raw) + "]"

    lines = []
    lines.append("// @generated by sage/comb.sage -- do not edit.")
    lines.append("//")
    lines.append("// Fixed-base (generator) precomputation table for bls12_381 G2 (over Fp2).")
    lines.append("// Per-position 4-bit window: COMB_TABLE[i][j] = (j + 1) * 16^i * G as the")
    lines.append("// affine coordinates (x, y). Each coordinate is an Fp2 element encoded as")
    lines.append("// `c1 || c0`, each big-endian over %d bytes (so %d bytes total). Window i" % (field_bytes, 2 * field_bytes))
    lines.append("// carries weight 16^i (low-weight first); j in 0..15 covers the digits 1..=15.")
    lines.append("pub const COMB_WINDOWS: usize = %d;" % windows)
    lines.append("pub static COMB_TABLE: [[([u8; %d], [u8; %d]); 15]; COMB_WINDOWS] = [" % (2 * field_bytes, 2 * field_bytes))
    base = (gx, gy)  # 16^0 * G
    for _ in range(windows):
        lines.append("    [")
        acc = base
        for j in range(1, 16):
            if j > 1:
                acc = ec_add(acc, base)
            x, y = acc
            lines.append("        (%s, %s)," % (coord(x), coord(y)))
        lines.append("    ],")
        for _ in range(4):  # base *= 16
            base = ec_add(base, base)
    lines.append("];")

    path = os.path.join(out_dir, "bls12_381_g2.rs")
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    print("%-8s field=%dB windows=%3d -> %s" % ("bls_g2", 2 * field_bytes, windows, path))


here = os.path.dirname(os.path.abspath(__file__))
out_dir = os.path.normpath(os.path.join(here, "..", "src", "params", "comb"))
os.makedirs(out_dir, exist_ok=True)
for c in curves:
    gen_curve(*c, out_dir=out_dir)
gen_edwards25519(out_dir=out_dir)
gen_edwards448(out_dir=out_dir)
gen_jubjub(out_dir=out_dir)
gen_bls12_381_g2(out_dir=out_dir)
