#!/usr/bin/env python3
"""
Secp256k1 Collision Search
==========================
Algorithm: Triangular Walk (Cycle 1) + Point Doubling (Cycle 2)
Repeated for N cycles to cover large key space distances.

Concept: Given two public keys A and B with midpoint C,
walk from C using triangularly increasing steps (1G, 2G, 3G, ...)
then double the endpoint, and repeat. Each cycle pair covers
exponentially growing distances.

Usage:
  python collision_search.py [steps_per_cycle] [num_cycles]
  Default: steps_per_cycle=10000000000, num_cycles=70

Input: 3 compressed public keys (33 bytes, 66 hex chars)
  A, B = target public keys
  C = midpoint public key (starting point)
"""

import hashlib
import sys
import time

from ecdsa import SECP256k1
from ecdsa.ellipticcurve import Point, INFINITY

CURVE = SECP256k1.curve
G = SECP256k1.generator
ORDER = SECP256k1.order
P = CURVE.p()

# Default parameters
CYCLE1_STEPS = 10_000_000_000
NUM_CYCLES = 70


def compress_point(pt):
    """Convert Point to compressed 33-byte format."""
    if pt == INFINITY:
        return b'\x00' * 33
    x = pt.x()
    y = pt.y()
    prefix = b'\x02' if y % 2 == 0 else b'\x03'
    return prefix + x.to_bytes(32, 'big')


def decompress_point(raw):
    """Convert compressed 33-byte to Point."""
    if len(raw) != 33:
        raise ValueError("Expected 33 bytes")
    prefix = raw[0]
    x = int.from_bytes(raw[1:], 'big')
    y_sq = (pow(x, 3, P) + 7) % P
    y = pow(y_sq, (P + 1) // 4, P)
    if y & 1 != (prefix - 2) & 1:
        y = P - y
    return Point(CURVE, x, y)


def point_from_hex(hex_str):
    raw = bytes.fromhex(hex_str.strip())
    return decompress_point(raw)


def triangular_walk(start_pt, num_steps, visited, targets):
    """
    Walk from start_pt adding 1*G, 2*G, 3*G, ... for num_steps steps.
    At each step, check if current point matches either target.
    Returns (end_point, collision_info).
    """
    current = start_pt

    for step in range(1, num_steps + 1):
        current = current + (step * G)

        if current == targets[0] or current == targets[1]:
            return current, (current, step)

        if visited is not None:
            pb = compress_point(current)
            h = hashlib.sha256(pb).digest()
            if h in visited:
                return current, (current, step)
            visited.add(h)

        if step % 1_000_000_000 == 0:
            pct = (step / num_steps) * 100
            print(f"    Triangular walk: {pct:.0f}% ({step:,}/{num_steps:,})", flush=True)

    return current, None


def main():
    global CYCLE1_STEPS, NUM_CYCLES

    print("Secp256k1 Collision Search")
    print("Algorithm: Triangular Walk + Doubling")
    print("=" * 60)

    if len(sys.argv) >= 2:
        CYCLE1_STEPS = int(sys.argv[1])
    if len(sys.argv) >= 3:
        NUM_CYCLES = int(sys.argv[2])

    print(f"Cycle1 steps (triangular): {CYCLE1_STEPS:,}")
    print(f"Total cycle pairs:         {NUM_CYCLES}")
    print()

    pub_a_hex = input("Enter public key A (compressed hex, 66 chars): ").strip()
    pub_b_hex = input("Enter public key B (compressed hex, 66 chars): ").strip()
    pub_c_hex = input("Enter public key C (midpoint, compressed hex, 66 chars): ").strip()

    print("\nParsing keys...")
    a_pt = point_from_hex(pub_a_hex)
    b_pt = point_from_hex(pub_b_hex)
    c_pt = point_from_hex(pub_c_hex)

    print(f"A: 0x{pub_a_hex}")
    print(f"B: 0x{pub_b_hex}")
    print(f"C: 0x{pub_c_hex}")
    print()

    targets = (a_pt, b_pt)
    visited = set()
    current = c_pt

    for cycle in range(1, NUM_CYCLES + 1):
        print(f"=== Cycle {cycle}/{NUM_CYCLES} ===")

        t0 = time.time()

        print("  Cycle 1: Triangular walk...")
        end_pt, collision = triangular_walk(current, CYCLE1_STEPS, visited, targets)

        if collision is not None:
            hit_pt, step = collision
            hit_hex = compress_point(hit_pt).hex()
            print(f"\n*** COLLISION FOUND ***")
            print(f"  Cycle: {cycle}")
            print(f"  During triangular walk, step: {step:,}")
            print(f"  Point: 0x{hit_hex}")
            sys.exit(0)

        current = end_pt
        elapsed = time.time() - t0
        print(f"  Cycle 1 completed in {elapsed:.2f}s")

        print("  Cycle 2: Doubling...")
        t1 = time.time()
        current = current + current

        if current == INFINITY:
            print("\n*** COLLISION: reached infinity ***")
            sys.exit(0)

        if current == targets[0] or current == targets[1]:
            hit_hex = compress_point(current).hex()
            print(f"\n*** COLLISION FOUND (doubling) ***")
            print(f"  Cycle: {cycle}")
            print(f"  Point: 0x{hit_hex}")
            sys.exit(0)

        if visited is not None:
            pb = compress_point(current)
            h = hashlib.sha256(pb).digest()
            if h in visited:
                hit_hex = pb.hex()
                print(f"\n*** COLLISION FOUND (doubling, visited) ***")
                print(f"  Cycle: {cycle}")
                print(f"  Point: 0x{hit_hex}")
                sys.exit(0)
            visited.add(h)

        print(f"  Cycle 2 completed in {time.time() - t1:.2f}s")
        print(f"  Unique visited: {len(visited):,}")

        if cycle % 10 == 0:
            pct = (cycle / NUM_CYCLES) * 100
            print(f"  Progress: {pct:.0f}%\n")

    print(f"\nSearch completed. No collision found after {NUM_CYCLES} cycles.")
    print(f"Unique points visited: {len(visited):,}")


if __name__ == "__main__":
    main()
