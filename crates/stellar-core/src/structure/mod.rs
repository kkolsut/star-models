//! Stellar structure: the four structure equations on a mass mesh, the
//! initial model, the solve driver with continuation, and the model output.

pub mod equations;
pub mod evolve;
pub mod initial;
pub mod local;
pub mod mesh;
pub mod mixing;
pub mod model;
pub mod remesh;
pub mod solve;
