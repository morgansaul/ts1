use k256::elliptic_curve::sec1::ToEncodedPoint;
use k256::elliptic_curve::PrimeField;
use k256::ProjectivePoint;
use k256::Scalar;
use k256::PublicKey;
use sha2::{Digest, Sha256};
use std::collections::HashSet;
use hex;

const CYCLE1_STEPS: u64 = 10_000_000_000;
const NUM_CYCLES: u32 = 70;

fn point_to_bytes(p: &ProjectivePoint) -> Vec<u8> {
    p.to_encoded_point(true).as_bytes().to_vec()
}

/// Execute triangular walk from `start` for `num_steps` steps.
/// Returns (final_point, Option<collision_step>).
/// Collision check is against `targets` and previously visited points.
fn triangular_walk(
    start: &ProjectivePoint,
    num_steps: u64,
    visited: &mut HashSet<Vec<u8>>,
    targets: &[ProjectivePoint; 2],
) -> (ProjectivePoint, Option<(ProjectivePoint, u64)>) {
    let mut current = *start;
    let g = ProjectivePoint::GENERATOR;

    for step in 1..=num_steps {
        let step_scalar = Scalar::from(step);
        let step_point = g * step_scalar;
        current = current + step_point;

        let bytes = point_to_bytes(&current);
        if !visited.insert(bytes) {
            return (current, Some((current, step)));
        }

        if current == targets[0] || current == targets[1] {
            return (current, Some((current, step)));
        }

        if step % 1_000_000_000 == 0 {
            println!("  Triangular walk: {:.0}%", (step as f64 / num_steps as f64) * 100.0);
        }
    }

    (current, None)
}

fn main() {
    println!("Secp256k1 Collision Search - Triangular Walk + Doubling");
    println!("======================================================");
    println!("Steps per Cycle 1: {}", CYCLE1_STEPS);
    println!("Total cycle pairs: {}", NUM_CYCLES);
    println!("Expected max distance: ~2^100");
    println!();

    let g = ProjectivePoint::GENERATOR;

    println!("Enter public key A (compressed hex, 66 chars):");
    let mut input = String::new();
    std::io::stdin().read_line(&mut input).unwrap();
    let pub_a = input.trim().to_string();
    let a_raw = hex::decode(&pub_a).unwrap();
    let a_pt = PublicKey::from_sec1_bytes(&a_raw).unwrap().to_projective();

    println!("Enter public key B (compressed hex, 66 chars):");
    input.clear();
    std::io::stdin().read_line(&mut input).unwrap();
    let pub_b = input.trim().to_string();
    let b_raw = hex::decode(&pub_b).unwrap();
    let b_pt = PublicKey::from_sec1_bytes(&b_raw).unwrap().to_projective();

    println!("Enter public key C (midpoint, compressed hex, 66 chars):");
    input.clear();
    std::io::stdin().read_line(&mut input).unwrap();
    let pub_c = input.trim().to_string();
    let c_raw = hex::decode(&pub_c).unwrap();
    let c_pt = PublicKey::from_sec1_bytes(&c_raw).unwrap().to_projective();

    println!("\nStarting search from C...");
    println!("A: 0x{}", pub_a);
    println!("B: 0x{}", pub_b);
    println!("C: 0x{}", pub_c);
    println!();

    let targets = [a_pt, b_pt];
    let mut visited: HashSet<Vec<u8>> = HashSet::new();
    let mut current = c_pt;

    for cycle in 1..=NUM_CYCLES {
        println!("=== Cycle {}/{} ===", cycle, NUM_CYCLES);

        let t0 = std::time::Instant::now();

        let (end_pt, collision) = triangular_walk(&current, CYCLE1_STEPS, &mut visited, &targets);

        if let Some((hit_pt, step)) = collision {
            let h = hex::encode(point_to_bytes(&hit_pt));
            println!("\n*** COLLISION FOUND ***");
            println!("  Cycle: {}", cycle);
            println!("  During triangular walk, step: {}", step);
            println!("  Point: 0x{}", h);
            std::process::exit(0);
        }

        current = end_pt;
        let elapsed = t0.elapsed();
        println!("  Cycle 1 done in {:.2}s", elapsed.as_secs_f64());

        // Cycle 2: point doubling
        println!("  Cycle 2: doubling...");
        let t1 = std::time::Instant::now();
        current = current + current;

        let bytes = point_to_bytes(&current);
        if !visited.insert(bytes) {
            let h = hex::encode(bytes);
            println!("\n*** COLLISION FOUND (doubling) ***");
            println!("  Cycle: {}", cycle);
            println!("  Point: 0x{}", h);
            std::process::exit(0);
        }

        if current == targets[0] || current == targets[1] {
            let h = hex::encode(point_to_bytes(&current));
            println!("\n*** COLLISION FOUND (doubling) ***");
            println!("  Cycle: {}", cycle);
            println!("  Point: 0x{}", h);
            std::process::exit(0);
        }

        println!("  Cycle 2 done in {:.2}s", t1.elapsed().as_secs_f64());

        println!("  Unique visited: {}", visited.len());

        if cycle % 10 == 0 {
            println!("  Overall progress: {:.0}%\n", (cycle as f64 / NUM_CYCLES as f64) * 100.0);
        }
    }

    println!("\nSearch finished. No collision found after {} cycles.", NUM_CYCLES);
    println!("Unique points visited: {}", visited.len());
}
