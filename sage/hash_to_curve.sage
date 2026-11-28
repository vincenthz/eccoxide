# Derive the constants of the RFC 9380 hash-to-curve suites on the SEC2 curves
# (P-256, P-384, P-521, secp256k1) and on curve25519 / edwards25519.
#
# Run with:   sage sage/hash_to_curve.sage        (plain `python3` works too)
#
# Prints, as ready-to-paste Rust, the two parameter files:
#
#     src/params/sec2_h2c.rs        for each SEC2 suite, the Simplified SWU
#                                   non-square Z and the constants of
#                                   sqrt_ratio_3mod4 (appendix F.2.1.2), plus
#                                   for secp256k1 the isogenous curve E' and
#                                   the 3-isogeny of appendix E.1
#     src/params/curve25519_h2c.rs  the constants of the Elligator 2 maps of
#                                   appendix G.2.1 / G.2.2 not already in the
#                                   tree
#
# separated by a `// ---- <path>` line. `cargo fmt` re-wraps the arrays.
#
# Z, E' and the isogeny are the ones of RFC 9380 sections 8.2-8.7 and appendix
# E.1; the sqrt_ratio and Elligator 2 constants are not published there. None
# of it is taken on faith: this asserts the conditions of section 6.6.2 on Z,
# that p = 3 mod 4 (resp. 5 mod 8 for curve25519) as the optimized routines
# require, c2^2 = -Z, that the secp256k1 isogeny sends points of E' onto E,
# that the edwards25519 rational map constant has sgn0 = 0 and sends the
# edwards25519 base point to the curve25519 one (the erratum 4730 sign), and
# runs each sqrt_ratio against its definition. The Rust test suite checks the
# whole pipeline against the RFC's appendix J vectors.


def is_square(a, p):
    a %= p
    return a == 0 or pow(a, (p - 1) // 2, p) == 1


def sqrt_3mod4(a, p):
    assert p % 4 == 3
    r = pow(a % p, (p + 1) // 4, p)
    assert r * r % p == a % p
    return r


def to_bytes(a, size):
    return list(int(a).to_bytes(size, "big"))


def sqrt_ratio_3mod4(u, v, p, z, c2):
    """Appendix F.2.1.2, step for step."""
    c1 = (p - 3) // 4
    tv1 = v * v % p
    tv2 = u * v % p
    tv1 = tv1 * tv2 % p
    y1 = pow(tv1, c1, p)
    y1 = y1 * tv2 % p
    y2 = y1 * c2 % p
    tv3 = y1 * y1 % p * v % p
    is_qr = tv3 == u % p
    return is_qr, (y1 if is_qr else y2)


def check_sqrt_ratio(p, z, c2):
    """sqrt_ratio(u, v) is (True, sqrt(u/v)) or (False, sqrt(Z*u/v))."""
    for u in range(1, 40):
        for v in (1, 2, 3, 5, 7, 1234567, p - 1):
            is_qr, y = sqrt_ratio_3mod4(u, v, p, z, c2)
            q = u * pow(v, -1, p) % p
            assert is_qr == is_square(q, p)
            assert y * y % p == (q if is_qr else z * q % p)


SEC2 = [
    # name, title, hash, p, A, B, Z, field bytes
    (
        "p256r1",
        "P-256",
        "SHA-256",
        2**256 - 2**224 + 2**192 + 2**96 - 1,
        -3,
        0x5AC635D8AA3A93E7B3EBBD55769886BC651D06B0CC53B0F63BCE3C3E27D2604B,
        -10,
        32,
    ),
    (
        "p384r1",
        "P-384",
        "SHA-384",
        2**384 - 2**128 - 2**96 + 2**32 - 1,
        -3,
        0xB3312FA7E23EE7E4988E056BE3F82D19181D9C6EFE8141120314088F5013875AC656398D8A2ED19D2A85C8EDD3EC2AEF,
        -12,
        48,
    ),
    (
        "p521r1",
        "P-521",
        "SHA-512",
        2**521 - 1,
        -3,
        0x51953EB9618E1C9A1F929A21A0B68540EEA2DA725B99B315F3B8B489918EF109E156193951EC7E937B1652C0BD3BB1BF073573DF883D2C34F1EF451FD46B503F00,
        -4,
        66,
    ),
]

# secp256k1: E: y^2 = x^3 + 7, mapped through E': y'^2 = x'^3 + A'x' + B'
K1_P = 2**256 - 2**32 - 977
K1_ISO_A = 0x3F8731ABDD661ADCA08A5558F0F5D272E953D363CB6F0E5D405447C01A444533
K1_ISO_B = 1771
K1_Z = -11

# appendix E.1, k_(i,j) ascending in x'
K1_ISO_K1 = [
    0x8E38E38E38E38E38E38E38E38E38E38E38E38E38E38E38E38E38E38DAAAAA8C7,
    0x07D3D4C80BC321D5B9F315CEA7FD44C5D595D2FC0BF63B92DFFF1044F17C6581,
    0x534C328D23F234E6E2A413DECA25CAECE4506144037C40314ECBD0B53D9DD262,
    0x8E38E38E38E38E38E38E38E38E38E38E38E38E38E38E38E38E38E38DAAAAA88C,
]
K1_ISO_K2 = [
    0xD35771193D94918A9CA34CCBB7B640DD86CD409542F8487D9FE6B745781EB49B,
    0xEDADC6F64383DC1DF7C4B2D51B54225406D36B641F5E41BBC52A56612A8C6D14,
]
K1_ISO_K3 = [
    0x4BDA12F684BDA12F684BDA12F684BDA12F684BDA12F684BDA12F684B8E38E23C,
    0xC75E0C32D5CB7C0FA9D0A54B12A0A6D5647AB046D686DA6FDFFC90FC201D71A3,
    0x29A6194691F91A73715209EF6512E576722830A201BE2018A765E85A9ECEE931,
    0x2F684BDA12F684BDA12F684BDA12F684BDA12F684BDA12F684BDA12F38E38D84,
]
K1_ISO_K4 = [
    0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFF93B,
    0x7A06534BB8BDB49FD5E9E6632722C2989467C1BFC8E8D978DFB425D2685C2573,
    0x6484AA716545CA2CF3A70C3FA8FE337E0A3D21162F0D6299A7BF8192BFD2A76F,
]


def check_sswu_z(p, a, b, z):
    """The criteria of section 6.6.2 that can be checked cheaply."""
    assert not is_square(z, p), "Z must be a non-square"
    assert z % p != p - 1, "Z must not be -1"
    # g(B / (Z * A)) must be square
    x = b * pow(z * a % p, -1, p) % p
    assert is_square((x * x * x + a * x + b) % p, p)


def poly(coeffs, x, p, monic):
    """coeffs ascending, with an implicit leading 1 when monic."""
    acc = 1 if monic else 0
    for c in reversed(coeffs):
        acc = (acc * x + c) % p
    return acc


def k1_iso_map(xp, yp):
    p = K1_P
    x_num = poly(K1_ISO_K1, xp, p, False)
    x_den = poly(K1_ISO_K2, xp, p, True)
    y_num = poly(K1_ISO_K3, xp, p, False)
    y_den = poly(K1_ISO_K4, xp, p, True)
    x = x_num * pow(x_den, -1, p) % p
    y = yp * y_num % p * pow(y_den, -1, p) % p
    return x, y


def check_k1_isogeny():
    p = K1_P
    found = 0
    xp = 1
    while found < 16:
        xp += 1
        g = (xp**3 + K1_ISO_A * xp + K1_ISO_B) % p
        if not is_square(g, p):
            continue
        yp = sqrt_3mod4(g, p)
        x, y = k1_iso_map(xp, yp)
        assert (y * y - x**3 - 7) % p == 0, "isogeny must land on E"
        found += 1


# curve25519 / edwards25519
C25519_P = 2**255 - 19
C25519_J = 486662
# RFC 7748 section 4.1 base points; the v printed there is negated by erratum
# 4730 so that the birational map sends it to the edwards25519 base point
C25519_U = 9
C25519_V = (2**255 - 19) - 14781619447589544791020593568409986887264606134616475288964881837755586237401
ED25519_X = 15112221349535400772501151409588531511454012693041857206046113283949847762202
ED25519_Y = 46316835694926478169428394003475163141307993866256225615783033603165251855960
SQRT_M1 = 0x2B8324804FC1DF0B2B4D00993DFBD7A72F431806AD2FE478C4EE1B274A0EA0B0


def c25519_constants():
    p = C25519_P
    assert p % 8 == 5
    assert SQRT_M1 * SQRT_M1 % p == p - 1
    # c2 = 2^((p + 3) / 8) of map_to_curve_elligator2_curve25519
    c2 = pow(2, (p + 3) // 8, p)
    # c1 = sqrt(-486664) of map_to_curve_elligator2_edwards25519, sgn0 = 0
    a = (-486664) % p
    r = pow(a, (p + 3) // 8, p)
    if r * r % p != a:
        r = r * SQRT_M1 % p
    assert r * r % p == a
    c1 = r if r % 2 == 0 else p - r
    assert c1 % 2 == 0
    # the edwards25519 base point maps to the curve25519 one (erratum 4730)
    assert c1 * C25519_U * pow(C25519_V, -1, p) % p == ED25519_X
    assert (C25519_U - 1) * pow(C25519_U + 1, -1, p) % p == ED25519_Y
    return c2, c1


def rust_array(name, raw, indent, doc):
    pad = " " * indent
    out = []
    for line in doc:
        out.append(pad + "/// " + line if line else pad + "///")
    out.append("%spub const %s: [u8; %d] = [" % (pad, name, len(raw)))
    for i in range(0, len(raw), 16):
        out.append(pad + "    " + ", ".join("0x%02x" % b for b in raw[i : i + 16]) + ",")
    out.append(pad + "];")
    return "\n".join(out)


def rust_table(name, values, size, indent, doc):
    pad = " " * indent
    out = []
    for line in doc:
        out.append(pad + "/// " + line if line else pad + "///")
    out.append("%spub const %s: [[u8; %d]; %d] = [" % (pad, name, size, len(values)))
    for i, v in enumerate(values):
        raw = to_bytes(v, size)
        out.append(pad + "    // k_(K,%d)" % i)
        out.append(pad + "    [")
        for j in range(0, len(raw), 16):
            out.append(pad + "        " + ", ".join("0x%02x" % b for b in raw[j : j + 16]) + ",")
        out.append(pad + "    ],")
    out.append(pad + "];")
    return "\n".join(out)


def sqrt_ratio_items(p, z, size):
    c1 = (p - 3) // 4
    c2 = sqrt_3mod4(-z, p)
    c2 = c2 if c2 % 2 == 0 else p - c2
    assert c2 * c2 % p == (-z) % p
    check_sqrt_ratio(p, z % p, c2)
    return [
        rust_array(
            "Z_BYTES",
            to_bytes(z % p, size),
            4,
            ["`Z = %d`, the Simplified SWU non-square of the suites" % z],
        ),
        rust_array(
            "SQRT_RATIO_C1_BYTES",
            to_bytes(c1, size),
            4,
            ["`c1 = (p - 3) / 4` of the `sqrt_ratio` of RFC 9380 appendix F.2.1.2"],
        ),
        rust_array(
            "SQRT_RATIO_C2_BYTES",
            to_bytes(c2, size),
            4,
            [
                "`c2 = sqrt(-Z)` of the `sqrt_ratio` of RFC 9380 appendix F.2.1.2",
                "",
                "Either root serves: they differ by a sign the caller normalizes away",
                "with `sgn0`. This is the even one.",
            ],
        ),
    ]


def sec2_file():
    out = [
        "// Hash-to-curve parameters of the SEC2 suites of RFC 9380 (sections 8.2,",
        "// 8.3, 8.4 and 8.7): the Simplified SWU non-square `Z`, the constants of",
        "// `sqrt_ratio_3mod4` (appendix F.2.1.2) which the RFC does not publish, and",
        "// for secp256k1 the isogenous curve `E'` and the 3-isogeny of appendix E.1.",
        "// Derived, with the relations they have to satisfy asserted, by",
        "// `sage/hash_to_curve.sage`; see `src/curve/hash_to_curve.rs` for what",
        "// evaluates them.",
    ]
    for name, title, hash_name, p, a, b, z, size in SEC2:
        assert p % 4 == 3
        check_sswu_z(p, a % p, b, z % p)
        out.append("")
        out.append(
            "/// Parameters of the `%s_XMD:%s_SSWU_{RO,NU}_` suites, mapping straight"
            % (title.replace("-", ""), hash_name)
        )
        out.append("/// onto the curve (`A·B != 0`).")
        out.append('#[cfg(feature = "%s")]' % name)
        out.append("pub mod %s {" % name)
        out.append("\n\n".join(sqrt_ratio_items(p, z, size)))
        out.append("}")

    p = K1_P
    assert p % 4 == 3
    check_sswu_z(p, K1_ISO_A, K1_ISO_B, K1_Z % p)
    check_k1_isogeny()
    out.append("")
    out.append("/// Parameters of the `secp256k1_XMD:SHA-256_SSWU_{RO,NU}_` suites, mapping")
    out.append("/// onto the 3-isogenous `E': y'^2 = x'^3 + A'x' + B'` since secp256k1 has")
    out.append("/// `A = 0`.")
    out.append('#[cfg(feature = "p256k1")]')
    out.append("pub mod p256k1 {")
    items = [
        rust_array("ISO_A_BYTES", to_bytes(K1_ISO_A, 32), 4, ["`A'` of the isogenous curve `E'`"]),
        rust_array("ISO_B_BYTES", to_bytes(K1_ISO_B, 32), 4, ["`B' = 1771` of the isogenous curve `E'`"]),
    ] + sqrt_ratio_items(p, K1_Z, 32) + [
        rust_table("ISO_K1_BYTES", K1_ISO_K1, 32, 4, ["`k_(1,i)`: the coefficients of `x_num`, ascending in `x'`"]),
        rust_table(
            "ISO_K2_BYTES",
            K1_ISO_K2,
            32,
            4,
            ["`k_(2,i)`: the coefficients of `x_den`, ascending in `x'`, without the", "leading 1"],
        ),
        rust_table("ISO_K3_BYTES", K1_ISO_K3, 32, 4, ["`k_(3,i)`: the coefficients of `y_num`, ascending in `x'`"]),
        rust_table(
            "ISO_K4_BYTES",
            K1_ISO_K4,
            32,
            4,
            ["`k_(4,i)`: the coefficients of `y_den`, ascending in `x'`, without the", "leading 1"],
        ),
    ]
    out.append("\n\n".join(items))
    out.append("}")
    return "\n".join(out)


def curve25519_file():
    c2, c1 = c25519_constants()
    out = [
        "// Hash-to-curve parameters of the curve25519 / edwards25519 suites of RFC",
        "// 9380 (section 8.5): the constants of the Elligator 2 maps of appendix",
        "// G.2.1 and G.2.2 not already in the tree (`J` is small, `sqrt(-1)` and the",
        "// `(p - 5) / 8` exponentiation are the field's own). Derived, with the",
        "// relations they have to satisfy asserted, by `sage/hash_to_curve.sage`;",
        "// see `src/curve/curve25519/hash_to_curve.rs` for what evaluates them.",
        "",
        rust_array(
            "ELL2_C2_BYTES",
            to_bytes(c2, 32),
            0,
            ["`c2 = 2^((p + 3) / 8)` of `map_to_curve_elligator2_curve25519`"],
        ),
        "",
        rust_array(
            "EDWARDS_C1_BYTES",
            to_bytes(c1, 32),
            0,
            [
                "`c1 = sqrt(-486664)` of `map_to_curve_elligator2_edwards25519`, the root",
                "with `sgn0 = 0`: the one sending the edwards25519 base point to the",
                "curve25519 one (RFC 9380 section 6.8.1, erratum 4730).",
            ],
        ),
    ]
    return "\n".join(out)


print("// ---- src/params/sec2_h2c.rs")
print(sec2_file())
print("// ---- src/params/curve25519_h2c.rs")
print(curve25519_file())
