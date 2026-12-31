// P0 — 2D plane-strain elasticity patch test on a structured Quad4 mesh
//
// Run with (from `programs/`):
//     cargo run --bin p0_patchtest_elasticity          # default n = 8
//     cargo run --bin p0_patchtest_elasticity -- 16    # n = 16
//
// Purpose: verify the base linear-FEM chain that every later contact stage
// reuses (mesh -> stiffness -> penalty Dirichlet -> sparse Cholesky -> error).
// A bilinear (Q4) element reproduces a linear displacement field exactly, so the
// interior solution matches the exact field up to the penalty error ~ E/alpha
// (which does not vanish under mesh refinement -- expected, see verdict).
//
// Exact field (plane strain, linear):
//     u(x, y) = (0.10 x + 0.02 y, -0.05 x + 0.30 y)
//     eps = [[0.10, -0.015], [-0.015, 0.30]]   (constant, eps_xy = (∂u/∂y + ∂v/∂x)/2)

use std::time::Instant;

use faer::Side;
use faer::prelude::*;
use faer::sparse::SparseColMat;

use ansatz::element::quad4::Quad4;
use ansatz::element::seg2::Seg2;
use ansatz::node::Node;
use ansatz::operation::elasticity::{
    Lame, displacement_penalty, energy_error, l2_error, stiffness,
};
use ansatz::sparse_vector::try_new_from_doublet;

// Material (plane strain).
const E: f64 = 1000.0;
const NU: f64 = 0.3;

// Penalty used for the essential boundary condition (same order as ansatz examples).
const ALPHA: f64 = 1e7;

fn exact_displacement(x: [f64; 2]) -> [f64; 2] {
    [0.10 * x[0] + 0.02 * x[1], -0.05 * x[0] + 0.30 * x[1]]
}

fn exact_strain(_x: [f64; 2]) -> [[f64; 2]; 2] {
    [[0.10, -0.015], [-0.015, 0.30]]
}

fn main() {
    let n: usize = std::env::args()
        .nth(1)
        .and_then(|a| a.parse().ok())
        .unwrap_or(8);

    let h = 1.0 / n as f64;
    let side = n + 1;
    let node_id = |i: usize, j: usize| j * side + i;
    let coord = |i: usize, j: usize| [i as f64 * h, j as f64 * h];

    // --- mesh (structured, id = j*(n+1) + i) ---
    let quads: Vec<Quad4<2>> = (0..n)
        .flat_map(|j| {
            (0..n).map(move |i| {
                Quad4::new(
                    Node::new(node_id(i, j), coord(i, j)),
                    Node::new(node_id(i + 1, j), coord(i + 1, j)),
                    Node::new(node_id(i + 1, j + 1), coord(i + 1, j + 1)),
                    Node::new(node_id(i, j + 1), coord(i, j + 1)),
                )
            })
        })
        .collect();

    // --- boundary edges of the unit square ---
    let mut edges: Vec<Seg2<2>> = Vec::new();
    for i in 0..n {
        edges.push(Seg2::new(
            Node::new(node_id(i, 0), coord(i, 0)),
            Node::new(node_id(i + 1, 0), coord(i + 1, 0)),
        ));
        edges.push(Seg2::new(
            Node::new(node_id(i, n), coord(i, n)),
            Node::new(node_id(i + 1, n), coord(i + 1, n)),
        ));
    }
    for j in 0..n {
        edges.push(Seg2::new(
            Node::new(node_id(0, j), coord(0, j)),
            Node::new(node_id(0, j + 1), coord(0, j + 1)),
        ));
        edges.push(Seg2::new(
            Node::new(node_id(n, j), coord(n, j)),
            Node::new(node_id(n, j + 1), coord(n, j + 1)),
        ));
    }

    let n_dofs = side * side * 2;
    let lame = Lame::plane_strain(E, NU);
    let (lambda, mu) = (lame.lambda, lame.mu);

    let t0 = Instant::now();

    let mut triplets = stiffness(&quads, lambda, mu);
    let (pt, pd) = displacement_penalty(&edges, ALPHA, exact_displacement);
    triplets.extend(pt);
    let doublets = pd;

    let k = SparseColMat::<usize, f64>::try_new_from_triplets(n_dofs, n_dofs, &triplets)
        .expect("failed to assemble stiffness");
    let f = try_new_from_doublet(n_dofs, &doublets).expect("failed to assemble load");
    let d = k
        .sp_cholesky(Side::Lower)
        .expect("Cholesky factorization failed")
        .solve(&f);
    let elapsed = t0.elapsed();

    // --- verification ---
    let l2 = l2_error(&quads, |id, p| d[id * 2 + p], exact_displacement);
    let energy = energy_error(
        &quads,
        |id, p| d[id * 2 + p],
        exact_strain,
        lambda,
        mu,
    );
    // Exact energy norm sqrt(∫ eps:C:eps) = sqrt(lam*(tr eps)^2 + 2*mu*eps:eps)
    let tr = 0.10 + 0.30;
    let eps_sq = 0.10_f64.powi(2) + 0.30_f64.powi(2) + 2.0 * 0.015_f64.powi(2);
    let energy_exact = (lambda * tr * tr + 2.0 * mu * eps_sq).sqrt();
    let energy_rel = energy / energy_exact;

    let mut nodal_err = 0.0_f64;
    for j in 0..side {
        for i in 0..side {
            let id = node_id(i, j);
            let exact = exact_displacement(coord(i, j));
            for p in 0..2 {
                nodal_err = nodal_err.max((d[id * 2 + p] - exact[p]).abs());
            }
        }
    }

    println!("== P0 plane-strain elasticity patch test (Q4, structured) ==");
    println!("  n = {n} (h = {h:.4}), {} quad elements, {} boundary edges, {n_dofs} dofs", quads.len(), edges.len());
    println!("  L2 error            : {l2:.3e}   (norm of exact field ~1.0)");
    println!("  energy-norm error   : {energy:.3e}   (exact = {energy_exact:.3e}, rel = {energy_rel:.3e})");
    println!("  max nodal |u_h - u| : {nodal_err:.3e}   (penalty BC error ~ E/alpha)");
    println!("  assembly+solve time : {elapsed:.3?}");

    // Tolerance is the penalty floor (~E/alpha), not the discretization error:
    // it stays constant under refinement, which is the point of showing it.
    let ok = nodal_err < 1e-4 && energy_rel < 1e-3;
    println!("  verdict             : {}", if ok { "PASS" } else { "FAIL" });
    assert!(ok, "patch test failed: penalty BC or assembly is wrong");
}
