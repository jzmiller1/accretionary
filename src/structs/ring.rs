use crate::{consts::KM_PER_AU, structs::Planetesimal, utils::random_id};

use rand::RngCore;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Ring {
    /// Distance of the middle of the ring from the center of the planet in AU: where the moon broke up.
    pub a: f64,
    /// In solar masses.
    pub mass: f64,
    /// In km. Two radii of the moon that broke up, which is a rule of thumb.
    pub width: f64,
    pub id: String,
}

impl Ring {
    /// Nearest and farthest edge, in AU from the center of the planet.
    pub fn edges(&self) -> (f64, f64) {
        let half = self.width / 2.0 / KM_PER_AU;
        (self.a - half, self.a + half)
    }

    pub fn from_planet(roche_limit: f64, moon: &Planetesimal) -> Self {
        Ring {
            a: roche_limit,
            mass: moon.mass,
            width: moon.radius * 2.0,
            id: moon.id.clone(),
        }
    }

    pub fn new(a: f64, mass: f64, width: f64, rng: &mut dyn RngCore) -> Self {
        Ring {
            a,
            mass,
            width,
            id: random_id(rng),
        }
    }
}
