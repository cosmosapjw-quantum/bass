//! Linear primordial perturbations on a nonperturbative Bianchi background
//! (R160-CLOUD, research/r160_cloud_perturbed_lie_sky/THEORY.md).
//!
//! The background (any Bianchi algebra, finite shear and radiation anisotropy) is
//! integrated once; every Fourier label k of the flat symbol (THEORY D1) then evolves
//! the linear Einstein-Boltzmann system of D3-D6 in the 1+3 orthonormal frame, with
//! all type dependence entering through the Lie data (N, A) and the Lie-generated
//! photon potentials of `geom::lie`. The line of sight runs on exact background rays
//! (D8) and the covariance of the observed T/E/B harmonics is assembled in D9.
pub mod algebra;
pub mod background;
pub mod covariance;
pub mod los;
pub mod mode;
