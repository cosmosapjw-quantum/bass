//! Lie-generated commutation functions, Levi-Civita connection and spatial
//! curvature of a homogeneous orthonormal frame and of its linear perturbation
//! (R160 THEORY D1-D3).
//!
//! Index conventions are those of `geom::group::BianchiGroup`:
//! `c[mu][a][b] = c^mu_ab` with `[e_a, e_b] = c^mu_ab e_mu` and
//! `g[mu][a][b] = Gamma^mu_ab` with `nabla_{e_a} e_b = Gamma^mu_ab e_mu` (Koszul).
//! All quantities are Hubble-normalized: `c` is built from (N, A) of `geom::lie`,
//! and the frame derivative acting on a perturbation is the operator `d = D/H`.
//! For the flat symbol of D1 every component of `d` is a complex number
//! (`i kappa_a + A_a`); the formulas below never reorder two derivatives, so the
//! same expressions hold for an exact representation once `d` acts on a vector.
use nalgebra::Complex;

pub type C64 = Complex<f64>;
pub type T3 = [[f64; 3]; 3];
pub type CT3 = [[C64; 3]; 3];
pub type CR3 = [[[C64; 3]; 3]; 3];

const ZERO: C64 = C64 { re: 0.0, im: 0.0 };

#[inline]
pub fn eps(i: usize, j: usize, k: usize) -> f64 {
    match (i, j, k) {
        (0, 1, 2) | (1, 2, 0) | (2, 0, 1) => 1.0,
        (0, 2, 1) | (2, 1, 0) | (1, 0, 2) => -1.0,
        _ => 0.0,
    }
}

pub fn complex_tensor(t: &T3) -> CT3 {
    std::array::from_fn(|i| std::array::from_fn(|j| C64::new(t[i][j], 0.0)))
}

pub fn trace(t: &CT3) -> C64 {
    t[0][0] + t[1][1] + t[2][2]
}

pub fn matmul(a: &CT3, b: &CT3) -> CT3 {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum()))
}

pub fn commutator(a: &CT3, b: &CT3) -> CT3 {
    let ab = matmul(a, b);
    let ba = matmul(b, a);
    std::array::from_fn(|i| std::array::from_fn(|j| ab[i][j] - ba[i][j]))
}

/// c^mu_ab = eps_abd N^{d mu} + A_a delta^mu_b - A_b delta^mu_a (D1.1).
pub fn commutation_functions(n: &T3, a: &[f64; 3]) -> CR3 {
    std::array::from_fn(|mu| {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let mut s = 0.0;
                for (d, row) in n.iter().enumerate() {
                    s += eps(i, j, d) * row[mu];
                }
                if mu == j {
                    s += a[i];
                }
                if mu == i {
                    s -= a[j];
                }
                C64::new(s, 0.0)
            })
        })
    })
}

/// Koszul connection Gamma^mu_ab = (c_mu_ab - c_a_b_mu + c_b_mu_a)/2, linear in c.
pub fn connection(c: &CR3) -> CR3 {
    std::array::from_fn(|mu| {
        std::array::from_fn(|a| std::array::from_fn(|b| 0.5 * (c[mu][a][b] - c[a][b][mu] + c[b][mu][a])))
    })
}

/// Ricci tensor R_bd of a homogeneous frame (THEORY (D3.4) without derivatives).
pub fn ricci(c: &CR3, g: &CR3) -> CT3 {
    std::array::from_fn(|b| {
        std::array::from_fn(|d| {
            let mut s = ZERO;
            for a in 0..3 {
                for m in 0..3 {
                    s += g[a][a][m] * g[m][d][b] - g[a][d][m] * g[m][a][b] - c[m][a][d] * g[a][m][b];
                }
            }
            s
        })
    })
}

/// Perturbed-frame commutation functions dc~ (THEORY (D2.1)) for the metric
/// perturbation `gamma` (symmetric, background orthonormal components).
pub fn perturbed_commutators(c: &CR3, gamma: &CT3, d: &[C64; 3]) -> CR3 {
    std::array::from_fn(|nu| {
        std::array::from_fn(|a| {
            std::array::from_fn(|b| {
                let mut s = 0.5 * (d[b] * gamma[a][nu] - d[a] * gamma[b][nu]);
                for m in 0..3 {
                    s += 0.5 * c[m][a][b] * gamma[m][nu];
                    s -= 0.5 * gamma[b][m] * c[nu][a][m];
                    s -= 0.5 * gamma[a][m] * c[nu][m][b];
                }
                s
            })
        })
    })
}

/// Lie-data form (dN, dA) of an object antisymmetric in its lower pair
/// (THEORY (D2.2)). Returns dN (expected symmetric) and dA.
pub fn lie_split(dc: &CR3) -> (CT3, [C64; 3]) {
    let da: [C64; 3] = std::array::from_fn(|a| 0.5 * (0..3).map(|m| dc[m][a][m]).sum::<C64>());
    let dn = std::array::from_fn(|r| {
        std::array::from_fn(|nu| {
            let mut s = ZERO;
            for a in 0..3 {
                for b in 0..3 {
                    s += 0.5 * eps(r, a, b) * dc[nu][a][b];
                }
                s -= eps(r, a, nu) * da[a];
            }
            s
        })
    });
    (dn, da)
}

/// Linearized Ricci tensor of the perturbed frame, (D3.4) linearized in (dc, dGamma)
/// with `d` acting on perturbation amplitudes only. Returns (symmetric part,
/// largest modulus of the antisymmetric part); the latter vanishes for exact
/// representations and measures the flat-symbol commutator error otherwise.
pub fn linear_ricci(c: &CR3, g: &CR3, dc: &CR3, d: &[C64; 3]) -> (CT3, f64) {
    let dg = connection(dc);
    let r: CT3 = std::array::from_fn(|b| {
        std::array::from_fn(|dd| {
            let mut s = ZERO;
            for a in 0..3 {
                s += d[a] * dg[a][dd][b];
                s -= d[dd] * dg[a][a][b];
                for m in 0..3 {
                    s += dg[a][a][m] * g[m][dd][b] + g[a][a][m] * dg[m][dd][b];
                    s -= dg[a][dd][m] * g[m][a][b] + g[a][dd][m] * dg[m][a][b];
                    s -= dc[m][a][dd] * g[a][m][b] + c[m][a][dd] * dg[a][m][b];
                }
            }
            s
        })
    });
    let mut anti = 0.0f64;
    let sym = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            anti = anti.max((0.5 * (r[i][j] - r[j][i])).norm());
            0.5 * (r[i][j] + r[j][i])
        })
    });
    (sym, anti)
}

/// Background Codazzi combination -(Gamma^m_bb K_ma + Gamma^m_ba K_bm). With
/// K = +h'/2 (positive for expansion) it equals -8 pi G q_a / H^2 for the background
/// energy flux q (zero when untilted).
pub fn background_codazzi(g: &CR3, k: &CT3) -> [C64; 3] {
    std::array::from_fn(|al| {
        let mut s = ZERO;
        for b in 0..3 {
            for m in 0..3 {
                s -= g[m][b][b] * k[m][al] + g[m][b][al] * k[b][m];
            }
        }
        s
    })
}

/// Momentum constraint residual of the perturbation (THEORY (D3.5) with the sign
/// erratum of R160 Phase 7), Hubble-normalized: div zeta - D theta + 3 dq with
/// `k` = K/H, `z` = zeta/H, `dq` = dq/H^2. With K = +h'/2 the constraint reads
/// D_b K^b_a - D_a K = -8 pi G q_a (MB95: k^2 eta' = 4 pi G a^2 (rho + P) theta).
pub fn momentum_constraint(
    c: &CR3,
    g: &CR3,
    dc: &CR3,
    d: &[C64; 3],
    k: &CT3,
    z: &CT3,
    dq: &[C64; 3],
) -> [C64; 3] {
    let _ = c;
    let dg = connection(dc);
    let trz = trace(z);
    std::array::from_fn(|al| {
        let mut s = -d[al] * trz + 3.0 * dq[al];
        for b in 0..3 {
            s += d[b] * z[b][al];
            for m in 0..3 {
                s -= dg[m][b][b] * k[m][al] + g[m][b][b] * z[m][al];
                s -= dg[m][b][al] * k[b][m] + g[m][b][al] * z[b][m];
            }
        }
        s
    })
}

/// Hamiltonian constraint of the perturbation, Hubble-normalized:
/// dR + 2 theta d theta - 2 K:zeta - 16 pi G drho with theta = 3H and 8 pi G = 3.
pub fn hamiltonian_constraint(dr: &CT3, k: &CT3, z: &CT3, drho: C64) -> C64 {
    let mut kz = ZERO;
    for i in 0..3 {
        for j in 0..3 {
            kz += k[i][j] * z[i][j];
        }
    }
    trace(dr) + 6.0 * trace(z) - 2.0 * kz - 6.0 * drho
}

/// Axial vector w of dW/H = [Sigma, gamma]/2 with -(dW/H) n = w x n (THEORY (D4.2)).
pub fn frame_rotation_vector(sigma: &CT3, gamma: &CT3) -> [C64; 3] {
    let b = commutator(sigma, gamma);
    std::array::from_fn(|l| {
        let mut s = ZERO;
        for i in 0..3 {
            for k in 0..3 {
                s -= 0.25 * eps(i, l, k) * b[i][k];
            }
        }
        s
    })
}

/// Gamma(n, n)^mu = Gamma^mu_ab n^a n^b of a real homogeneous connection.
pub fn connection_on(g: &CR3, n: &[f64; 3]) -> [f64; 3] {
    std::array::from_fn(|mu| {
        let mut s = 0.0;
        for a in 0..3 {
            for b in 0..3 {
                s += g[mu][a][b].re * n[a] * n[b];
            }
        }
        s
    })
}

/// Gamma(n, v)^mu = Gamma^mu_ab n^a v^b of a real homogeneous connection.
pub fn connection_pair(g: &CR3, n: &[f64; 3], v: &[f64; 3]) -> [f64; 3] {
    std::array::from_fn(|mu| {
        let mut s = 0.0;
        for a in 0..3 {
            for b in 0..3 {
                s += g[mu][a][b].re * n[a] * v[b];
            }
        }
        s
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::group::BianchiGroup;
    use crate::geom::lie::{canonical_algebra, FAMILIES};
    use nalgebra::{Matrix3, Rotation3, Vector3};

    fn real(t: &CT3) -> Matrix3<f64> {
        Matrix3::from_fn(|i, j| t[i][j].re)
    }

    fn lie(family: &str, axis: [f64; 3], angle: f64) -> (T3, [f64; 3]) {
        let r = Rotation3::from_axis_angle(&nalgebra::Unit::new_normalize(Vector3::from(axis)), angle);
        canonical_algebra(family, 0.37, r.matrix()).expect("family")
    }

    // V1: connection and Ricci agree with BianchiGroup for every family, rotated.
    #[test]
    fn v1_background_curvature_matches_group() {
        for fam in FAMILIES {
            for (axis, angle) in [([1.0, 0.0, 0.0], 0.0), ([0.3, -0.5, 0.8], 0.9)] {
                let (n, a) = lie(fam, axis, angle);
                let c = commutation_functions(&n, &a);
                let g = connection(&c);
                let ric = real(&ricci(&c, &g));
                let grp = BianchiGroup::new([n[0][0], n[1][1], n[2][2], n[0][1], n[0][2], n[1][2]], a);
                let reference = grp.ricci3().transpose();
                assert!((ric - reference).amax() < 1e-12, "{fam}: {}", (ric - reference).amax());
                assert!((ric - ric.transpose()).amax() < 1e-12, "{fam}: symmetric Ricci");
                // Gamma(n, n) = n x (N n) + A - (A.n) n  (THEORY (D4.1)).
                let e = Vector3::new(0.2, -0.6, 0.77).normalize();
                let gnn = Vector3::from(connection_on(&g, &[e[0], e[1], e[2]]));
                let nm = Matrix3::from_fn(|i, j| n[i][j]);
                let av = Vector3::from(a);
                let expected = e.cross(&(nm * e)) + av - av.dot(&e) * e;
                assert!((gnn - expected).amax() < 1e-13, "{fam}: Gamma(n,n)");
            }
        }
    }

    fn sample_gamma() -> CT3 {
        let v = [[0.31, -0.12, 0.07], [-0.12, -0.44, 0.19], [0.07, 0.19, 0.25]];
        let w = [[0.05, 0.11, -0.03], [0.11, 0.02, 0.09], [-0.03, 0.09, -0.17]];
        std::array::from_fn(|i| std::array::from_fn(|j| C64::new(v[i][j], w[i][j])))
    }

    // V2: for d = 0, dc~ is the derivative of the exact c~ = P P c P^-1, P = 1 - gamma/2,
    // and its Lie-data form is symmetric with the expected trace.
    #[test]
    fn v2_perturbed_commutators_are_exact_derivatives() {
        for fam in FAMILIES {
            let (n, a) = lie(fam, [0.6, 0.2, -0.4], 1.3);
            let c = commutation_functions(&n, &a);
            let gam = sample_gamma();
            let dc = perturbed_commutators(&c, &gam, &[ZERO; 3]);
            for part in 0..2 {
                let gr: T3 = std::array::from_fn(|i| {
                    std::array::from_fn(|j| if part == 0 { gam[i][j].re } else { gam[i][j].im })
                });
                let exact = |eps_: f64| -> [[[f64; 3]; 3]; 3] {
                    let p = Matrix3::identity() - 0.5 * eps_ * Matrix3::from_fn(|i, j| gr[i][j]);
                    let pi = p.try_inverse().unwrap();
                    std::array::from_fn(|nu| {
                        std::array::from_fn(|i| {
                            std::array::from_fn(|j| {
                                let mut s = 0.0;
                                for x in 0..3 {
                                    for y in 0..3 {
                                        for m in 0..3 {
                                            s += p[(i, x)] * p[(j, y)] * c[m][x][y].re * pi[(m, nu)];
                                        }
                                    }
                                }
                                s
                            })
                        })
                    })
                };
                let h = 1e-5;
                let (up, dn) = (exact(h), exact(-h));
                for nu in 0..3 {
                    for i in 0..3 {
                        for j in 0..3 {
                            let fd = (up[nu][i][j] - dn[nu][i][j]) / (2.0 * h);
                            let lin = if part == 0 { dc[nu][i][j].re } else { dc[nu][i][j].im };
                            assert!((fd - lin).abs() < 1e-8, "{fam}: dc {nu}{i}{j} {fd} {lin}");
                        }
                    }
                }
            }
            let (dn_, _) = lie_split(&dc);
            for i in 0..3 {
                for j in 0..3 {
                    assert!((dn_[i][j] - dn_[j][i]).norm() < 1e-13, "{fam}: dN symmetric");
                }
            }
            // gamma = 2 eps 1 rescales c by (1 - eps).
            let iso: CT3 = std::array::from_fn(|i| std::array::from_fn(|j| C64::new(if i == j { 2.0 } else { 0.0 }, 0.0)));
            let dci = perturbed_commutators(&c, &iso, &[ZERO; 3]);
            for nu in 0..3 {
                for i in 0..3 {
                    for j in 0..3 {
                        assert!((dci[nu][i][j] + c[nu][i][j]).norm() < 1e-14);
                    }
                }
            }
        }
    }

    // V3a: for d = 0 the linear Ricci is the derivative of the exact Ricci of c~,
    // including the frame-perturbation term; V3b: type I plane wave closed form.
    #[test]
    fn v3_linear_ricci() {
        for fam in FAMILIES {
            let (n, a) = lie(fam, [-0.2, 0.9, 0.3], 0.7);
            let c = commutation_functions(&n, &a);
            let g = connection(&c);
            let gam = sample_gamma();
            let gr: CT3 = std::array::from_fn(|i| std::array::from_fn(|j| C64::new(gam[i][j].re, 0.0)));
            let dc = perturbed_commutators(&c, &gr, &[ZERO; 3]);
            let (lin, anti) = linear_ricci(&c, &g, &dc, &[ZERO; 3]);
            assert!(anti < 1e-13, "{fam}: antisymmetric part {anti} at d = 0");
            let exact = |e: f64| -> Matrix3<f64> {
                let ce: CR3 = std::array::from_fn(|nu| {
                    std::array::from_fn(|i| std::array::from_fn(|j| c[nu][i][j] + e * dc[nu][i][j]))
                });
                real(&ricci(&ce, &connection(&ce)))
            };
            let h = 1e-5;
            let fd = (exact(h) - exact(-h)) / (2.0 * h);
            assert!((fd - real(&lin)).amax() < 1e-8, "{fam}: {}", (fd - real(&lin)).amax());
        }
        // Type I, d = i k: dR_ij = (k^2 gamma_ij + k_i k_j tr gamma - k_m k_i gamma_jm - k_m k_j gamma_im)/2.
        let c = commutation_functions(&[[0.0; 3]; 3], &[0.0; 3]);
        let g = connection(&c);
        let k = [0.7, -1.3, 0.4];
        let d: [C64; 3] = std::array::from_fn(|i| C64::new(0.0, k[i]));
        let gam = sample_gamma();
        let dc = perturbed_commutators(&c, &gam, &d);
        let (lin, anti) = linear_ricci(&c, &g, &dc, &d);
        assert!(anti < 1e-14);
        let k2: f64 = k.iter().map(|x| x * x).sum();
        let tr = trace(&gam);
        for i in 0..3 {
            for j in 0..3 {
                let mut e = k2 * gam[i][j] + k[i] * k[j] * tr;
                for m in 0..3 {
                    e -= k[m] * k[i] * gam[j][m] + k[m] * k[j] * gam[i][m];
                }
                e *= 0.5;
                assert!((lin[i][j] - e).norm() < 1e-13, "type I plane wave {i}{j}");
            }
        }
    }

    #[test]
    fn frame_rotation_vector_matches_cross_product() {
        let s: CT3 = complex_tensor(&[[0.2, 0.05, -0.1], [0.05, -0.3, 0.07], [-0.1, 0.07, 0.1]]);
        let gam = sample_gamma();
        let w = frame_rotation_vector(&s, &gam);
        let b = commutator(&s, &gam);
        let e = [0.3, -0.4, 0.866];
        for i in 0..3 {
            // -(dW/H) e with dW/H = b/2, versus w x e.
            let lhs: C64 = -(0..3).map(|j| 0.5 * b[i][j] * e[j]).sum::<C64>();
            let rhs = w[(i + 1) % 3] * e[(i + 2) % 3] - w[(i + 2) % 3] * e[(i + 1) % 3];
            assert!((lhs - rhs).norm() < 1e-14);
        }
    }

    /// R161 P3 part 1 (E7): on Bianchi IX the left-invariant frame fields act on
    /// the spin-j block of the Wigner functions as -i J_a, so the scalar Laplacian
    /// for scale factors a_a is -sum_a J_a^2/a_a^2, an asymmetric rigid rotor. The
    /// flat symbol (commuting kappa on the sphere |kappa|^2 = j(j+1)) reproduces the
    /// mean of its spectrum exactly and its variance up to the factor
    /// 1 - 3/(4 j (j+1)), independently of the anisotropy: the trace-level
    /// flat-symbol defect is second order in |c|/kappa.
    #[test]
    fn bianchi_ix_laplacian_is_an_asymmetric_top_with_second_order_flat_defect() {
        use nalgebra::{Complex, DMatrix};
        for scales in [[1.0, 1.3, 0.8], [1.0, 3.0, 0.2]] {
            let w: Vec<f64> = scales.iter().map(|a: &f64| 1.0 / (a * a)).collect();
            let (sw, sw2) = (w.iter().sum::<f64>(), w.iter().map(|x| x * x).sum::<f64>());
            for twice_j in [2usize, 5, 14, 40] {
                let j = twice_j as f64 / 2.0;
                let d = twice_j + 1;
                let m = |k: usize| j - k as f64;
                let mut jz = DMatrix::<Complex<f64>>::zeros(d, d);
                let mut jp = DMatrix::<Complex<f64>>::zeros(d, d);
                for k in 0..d {
                    jz[(k, k)] = Complex::new(m(k), 0.0);
                    if k > 0 {
                        jp[(k - 1, k)] = Complex::new((j * (j + 1.0) - m(k) * (m(k) + 1.0)).sqrt(), 0.0);
                    }
                }
                let jm = jp.adjoint();
                let jx = (&jp + &jm) * Complex::new(0.5, 0.0);
                let jy = (&jp - &jm) * Complex::new(0.0, -0.5);
                let h = &jx * &jx * Complex::new(w[0], 0.0) + &jy * &jy * Complex::new(w[1], 0.0) + &jz * &jz * Complex::new(w[2], 0.0);
                let ev = h.clone().symmetric_eigenvalues();
                let n = d as f64;
                let mean = ev.iter().sum::<f64>() / n;
                let var = ev.iter().map(|e| (e - mean) * (e - mean)).sum::<f64>() / n;
                let s = j * (j + 1.0);
                let flat_mean = s * sw / 3.0;
                let flat_var = s * s * (2.0 / 45.0) * (3.0 * sw2 - sw * sw);
                assert!((mean / flat_mean - 1.0).abs() < 1e-12, "mean j={j}");
                let law = 1.0 - 3.0 / (4.0 * s);
                assert!((var / flat_var - law).abs() < 1e-10, "variance j={j}: {} vs {law}", var / flat_var);
            }
        }
    }
}
