#![forbid(unsafe_code)]
pub mod geometry;
pub mod math;
pub mod resonance;
pub mod scalar;
pub mod sky;
pub mod tensor;
pub mod tilted;
pub type Result<T> = std::result::Result<T, String>;
