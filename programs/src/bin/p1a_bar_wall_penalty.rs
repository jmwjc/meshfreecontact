// P1a — 1D elastic bar against a rigid wall, penalty contact, active-set loop
//
// Run with (from `programs/`):
//     cargo run --offline --release --bin p1a_bar_wall_penalty
//
// Problem: bar [0, L], axial stiffness EA, fixed at x = 0 (penalty Dirichlet,
// alpha = 1e7), tip load P > 0 at x = L, rigid wall at x = L + g0 (W).
// Gap convention (same as the review): separation positive,
//     g_N(u) = W - (x_node + u_node),
// contact when g_N < 0, reaction lambda = eps * (-g_N) >= 0.
//
// This first 1D case is exactly solvable. Without contact the tip displacement
// is u_tip = P L / (EA); contact is active iff P L / (EA) > g0, i.e.
// P_cr = EA g0 / L. With penalty contact at the tip:
//     lambda = eps * delta,   delta = (P L / (EA) - g0) / (1 + eps L / (EA))
// (the second term is the bar's own compliance, which is why the penalty
//  penetration floor is not simply E / eps here).
//
// Nothing new is added to `ansatz`: the contact term is the existing
// `bar::point_displacement_penalty` applied to the currently active nodes with
// the prescribed value u_bar = W - x_node, i.e. eps/2 * (u - u_bar)^2 for
// u > u_bar only (one-sided via the active set).

use faer::prelude::*;
use faer::sparse::SparseColMat;
use faer::Side;

use ansatz::element::poi1::Poi1;
use ansatz::element::seg2::Seg2;
use ansatz::node::Node;
use ansatz::operation::bar::{
    point_displacement_penalty, point_load, stiffness,
};
use ansatz::sparse_vector::try_new_from_doublet;

const L: f64 = 1.0;
const EA: f64 = 100.0;
const N_ELEM: usize = 10;
const ALPHA_FIX: f64 = 1e10; // penalty for the fixed end u(0) = 0

struct Solution {
    u_tip: f64,
    penetration: f64,
    reaction: f64,
    active: Vec<usize>,
    iters: usize,
}

/// One-sided penalty solve with an outer active-set loop: nodes with
/// g_N(u) < 0 are penalized to u_bar = W - x_node; repeat until the active set
/// stops changing.
fn solve(wall: f64, tip_load: f64, eps: f64) -> Solution {
    let n_nodes = N_ELEM + 1;
    let h = L / N_ELEM as f64;
    let coord = |i: usize| i as f64 * h;

    let bars: Vec<Seg2<1>> = (0..N_ELEM)
        .map(|i| Seg2::new(Node::new(i, [coord(i)]), Node::new(i + 1, [coord(i + 1)])))
        .collect();

    let mut active: Vec<usize> = Vec::new();
    let mut u: Vec<f64>;
    let mut iters = 0;

    let mut triplets;
    let mut doublets;
    loop {
        iters += 1;
        triplets = stiffness(&bars, EA);

        // fixed end u(0) = 0
        let (pt, pd) = point_displacement_penalty(&vec![Poi1::new(Node::new(0, [0.0]))], ALPHA_FIX, 0.0);
        triplets.extend(pt);

        doublets = point_load(&vec![Poi1::new(Node::new(n_nodes - 1, [L]))], [tip_load]);

        // contact: penalize active nodes to u_bar = wall - x_node (one-sided)
        for &i in &active {
            let u_bar = wall - coord(i);
            let (ct, cd) = point_displacement_penalty(&vec![Poi1::new(Node::new(i, [coord(i)]))], eps, u_bar);
            triplets.extend(ct);
            doublets.extend(cd);
        }
        doublets.extend(pd);

        let k = SparseColMat::<usize, f64>::try_new_from_triplets(n_nodes, n_nodes, &triplets)
            .expect("assemble failed");
        let f = try_new_from_doublet(n_nodes, &doublets).expect("load failed");
        let d = k
            .sp_cholesky(Side::Lower)
            .expect("Cholesky failed")
            .solve(&f);
        u = (0..n_nodes).map(|i| d[i]).collect();

        // update active set from g_N(u) = wall - (x_i + u_i) < 0
        let new_active: Vec<usize> = (0..n_nodes)
            .filter(|&i| coord(i) + u[i] - wall > 0.0)
            .collect();
        if new_active == active {
            break;
        }
        active = new_active;
        assert!(iters < 50, "active set did not settle");
    }

    let u_tip = u[n_nodes - 1];
    let g_n = wall - (L + u_tip);
    let penetration = (-g_n).max(0.0);
    let reaction = eps * penetration;
    Solution {
        u_tip,
        penetration,
        reaction,
        active,
        iters,
    }
}

fn main() {
    let g0 = 0.002;
    let wall = L + g0; // initial gap g0
    let p_cr = EA * g0 / L;

    println!("== P1a 1D bar vs rigid wall (penalty + active set) ==");
    println!("  L = {L}, EA = {EA}, n = {N_ELEM} elements, initial gap g0 = {g0}");
    println!("  critical tip load P_cr = EA*g0/L = {p_cr}\n");

    // 1) below / above the critical load: contact activation is a discrete switch
    for &p in &[0.1, 0.2, 0.5] {
        let s = solve(wall, p, 1e6);
        let u_free = p * L / EA;
        let analytic = if u_free <= g0 {
            (u_free, 0.0)
        } else {
            let delta = (u_free - g0) / (1.0 + 1e6 * L / EA);
            (u_free - delta, delta)
        };
        println!(
            "  P = {p:>4}: active = {:?}, iters = {}, u_tip = {:.6e} (free {:.6e}), \
             penetration = {:.3e} (analytic {:.3e}), reaction = {:.4} (analytic {:.4})",
            s.active, s.iters, s.u_tip, u_free, s.penetration, analytic.1, s.reaction, 1e6 * analytic.1
        );
    }

    // 2) penalty sweep at P = 0.5 > P_cr: penetration ~ 1/eps, penetration--stiffness tradeoff
    println!("\n  penalty sweep at P = 0.5 (contact active):");
    println!("  {:>10} {:>14} {:>14} {:>10} {:>12}", "eps", "penetration", "analytic", "rel.err", "reaction");
    let p = 0.5;
    let u_free = p * L / EA;
    for &eps in &[1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7] {
        let s = solve(wall, p, eps);
        let delta_exact = (u_free - g0) / (1.0 + eps * L / EA);
        let rel = (s.penetration - delta_exact).abs() / delta_exact;
        println!(
            "  {eps:>10.0e} {:>14.6e} {:>14.6e} {rel:>10.2e} {:>12.6}",
            s.penetration, delta_exact, s.reaction
        );
        assert!(rel < 1e-6, "penalty solution disagrees with the closed form");
    }

    println!("\n  verdict: PASS (all penalty cases match the closed form to 1e-6, floor set by the fixed-end penalty)");
}
