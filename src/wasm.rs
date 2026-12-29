//! JavaScript bindings.

use crate::accrete::Accrete;
use wasm_bindgen::prelude::*;

/// Generate planetary system from seed and primary star mass
#[wasm_bindgen]
pub fn planetary_system(seed: u64, stellar_mass: f64) -> JsValue {
    console_error_panic_hook::set_once();
    let mut accrete = Accrete::new(seed);
    accrete.stellar_mass = stellar_mass;
    let planetary_system = accrete.planetary_system();
    serde_wasm_bindgen::to_value(&planetary_system).unwrap()
}

/// Generate random planet from seed and primary star mass
#[wasm_bindgen]
pub fn planet(seed: u64, stellar_mass: f64) -> JsValue {
    console_error_panic_hook::set_once();
    let mut accrete = Accrete::new(seed);
    accrete.stellar_mass = stellar_mass;
    let planet = accrete.planet();
    serde_wasm_bindgen::to_value(&planet).unwrap()
}
